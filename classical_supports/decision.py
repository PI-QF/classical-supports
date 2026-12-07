"""Decide exact support compatibility and replay its certificates independently of SAT."""

from itertools import product
from math import isfinite, prod
from threading import Timer
from time import monotonic

from ._decision_fibers import FiberBudget, FiberSystem
from ._decision_grid import Grid
from ._decision_rup import RupChecker
from ._scan import scan_worlds


FORMAT = "classical-supports/decision-v1"


class _Limit(Exception):
    pass


def _tick(deadline):
    if deadline is not None and monotonic() >= deadline:
        raise _Limit("timeout")


def _natural(value, name):
    if type(value) is not int or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer")


def _solve(engine, deadline, assumptions=()):
    if deadline is None:
        return engine.solve(assumptions=assumptions)
    _tick(deadline)
    timer = Timer(max(0, deadline-monotonic()), engine.interrupt)
    timer.daemon = True
    timer.start()
    try:
        result = engine.solve_limited(assumptions=assumptions, expect_interrupt=True)
    finally:
        timer.cancel()
        timer.join()
        engine.clear_interrupt()
    _tick(deadline)
    if result is None:
        raise _Limit("solver interrupted")
    return result


def _bounded_vector(vector, cards):
    return (type(vector) is list and len(vector) == len(cards) and
            all(type(i) is int and 0 <= i < c for i, c in zip(vector, cards)))


def _check_refutation(grid, cuts, proof, deadline=None):
    if type(cuts) is not list or type(proof) is not list or not proof or proof[-1] != []:
        return False
    db = RupChecker(grid.nvars)
    for clause in grid.axioms():
        _tick(deadline)
        db.add(clause)
    for pair in cuts:
        if type(pair) is not list or len(pair) != 2:
            return False
        world, event = pair
        if (not _bounded_vector(world, grid.source_cards) or
                not _bounded_vector(event, grid.case.cards) or tuple(event) in grid.support):
            return False
        _tick(deadline)
        db.add(grid.cut(world, event))
    for clause in proof:
        _tick(deadline)
        if type(clause) is not list or not all(type(lit) is int and 1 <= abs(lit) <= grid.nvars
                                               for lit in clause):
            return False
        if not db.accepts(clause):
            return False
        db.add(clause)
    return True


def _split_proof(grid, cuts, deadline, remaining):
    """Make a RUP proof by exhaustive splitting if the native trace is not RUP."""
    checker = RupChecker(grid.nvars)
    for clause in grid.axioms():
        _tick(deadline)
        checker.add(clause)
    for world, event in cuts:
        checker.add(grid.cut(world, event))
    pending = [[]]
    proof = []
    while pending:
        _tick(deadline)
        clause = pending[-1]
        variable = checker.split_variable(clause)
        if variable == -1:
            raise RuntimeError("proof reconstruction found a satisfying assignment")
        if variable == 0:
            remaining -= len(clause) + 1
            if remaining < 0:
                raise _Limit("proof literal limit")
            checker.add(clause)
            proof.append(pending.pop())
        else:
            # The two child clauses together force the parent by unit propagation.
            pending.extend((clause + [variable], clause + [-variable]))
    return proof


def _refutation(grid, cuts, deadline, limit):
    from pysat.solvers import Glucose4
    limit -= sum(len(grid.cut(world, event))+1 for world, event in cuts)
    if limit < 1:
        raise _Limit("proof literal limit")
    # Re-solve just the recorded axioms/cuts with proof logging. This avoids
    # interpreting a trace that interleaves CDCL learning and external cuts.
    with Glucose4(with_proof=True) as prover:
        for clause in grid.axioms():
            _tick(deadline)
            prover.add_clause(clause)
        for world, event in cuts:
            _tick(deadline)
            prover.add_clause(grid.cut(world, event))
        if _solve(prover, deadline):
            raise RuntimeError("regenerated refutation instance was satisfiable")
        proof = []
        length = 0
        for line in prover.get_proof():
            _tick(deadline)
            if line.startswith("d "):
                continue  # A larger clause database preserves RUP.
            parts = [int(x) for x in line.split()]
            if not parts or parts[-1] != 0:
                raise RuntimeError("invalid native proof line")
            length += len(parts)
            if length > limit:
                raise _Limit("proof literal limit")
            proof.append(parts[:-1])
    if not proof or proof[-1]:
        if length+1 > limit:
            raise _Limit("proof literal limit")
        proof.append([])  # Glucose omits this on some level-zero conflicts.
    if not _check_refutation(grid, cuts, proof, deadline):
        proof = _split_proof(grid, cuts, deadline, limit)
    return proof


def _requirements(case, required):
    if required is None:
        return case.events
    support = set(case.events)
    rows = set()
    for row in required:
        if not isinstance(row, (tuple, list)) or not _bounded_vector(list(row), case.cards):
            raise ValueError("required events must be encoded outcomes")
        key = tuple(row)
        if key not in support:
            raise ValueError("required event is outside the allowed support")
        rows.add(key)
    return tuple(sorted(rows))


def _minimize_cuts(grid, cuts, deadline):
    """Deletion-minimize recorded indexed occurrences using SAT assumptions."""
    from pysat.solvers import Glucose4
    with Glucose4() as engine:
        for clause in grid.axioms():
            _tick(deadline)
            engine.add_clause(clause)
        if grid.nvars + len(cuts) >= 2**31-1:
            raise _Limit("selector variable limit")
        active = list(range(grid.nvars + 1, grid.nvars + 1 + len(cuts)))
        for selector, (world, event) in zip(active, cuts):
            _tick(deadline)
            engine.add_clause([-selector, *grid.cut(world, event)])
        if _solve(engine, deadline, active):
            raise RuntimeError("cut minimization requires a contradiction")
        core = set(engine.get_core() or ())
        active = [selector for selector in active if selector in core]
        for selector in tuple(active):
            index = active.index(selector)
            active.pop(index)
            if _solve(engine, deadline, active):
                active.insert(index, selector)
        return [cuts[i-grid.nvars-1] for i in active]


def decide(case, *, mode="district", strategy="lazy", required=None, minimize_cuts=False, max_worlds=1_000_000,
           max_entries=1_000_000, max_iterations=10_000, max_cuts=100_000,
           max_proof_literals=20_000_000,
           batch_size=32, timeout=None, scan_backend="auto"):
    """Return a JSON-compatible result for a validated, input-free Case.

    Lazy search scans a candidate model's finite product and learns at most
    batch_size forbidden occurrences per iteration. Eager search compiles all
    forbidden occurrences first. Limits give an explicit unknown result.
    """
    if scan_backend not in ("auto", "python", "numba"):
        raise ValueError("expected auto/python/numba scan backend")
    if mode == "uncompressed":
        mode = "fraser"
    if mode not in ("fraser", "district") or strategy not in ("lazy", "eager", "blockers"):
        raise ValueError("expected fraser/district mode and lazy/eager/blockers strategy")
    for value, name in ((max_worlds, "max_worlds"), (max_entries, "max_entries"),
                        (max_iterations, "max_iterations"), (max_cuts, "max_cuts"),
                        (batch_size, "batch_size"), (max_proof_literals, "max_proof_literals")):
        _natural(value, name)
    if not batch_size:
        raise ValueError("batch_size must be positive")
    if timeout is not None and (type(timeout) not in (float, int) or
                                not isfinite(timeout) or timeout < 0):
        raise ValueError("timeout must be finite and nonnegative")
    deadline = None if timeout is None else monotonic() + timeout
    requirements = _requirements(case, required)
    grid = Grid(case, mode, requirements)
    stats = dict(worlds=grid.world_count, entries=sum(grid.entries), solver_variables=grid.nvars,
                 iterations=0, scans=0, cuts=0)
    common = dict(format=FORMAT, fingerprint=case.fingerprint, mode=mode, strategy=strategy,
                  source_cards=list(grid.source_cards), anchors=grid.anchors, stats=stats)
    if requirements != case.events:
        common["required"] = [list(row) for row in requirements]
    try:
        _tick(deadline)
        if strategy != "blockers" and grid.world_count > max_worlds:
            raise _Limit("world limit")
        if sum(grid.entries) > max_entries or grid.nvars >= 2**31-1:
            raise _Limit("response-entry or SAT variable limit")
        if not requirements:
            event = case.events[0]  # Case guarantees at least one allowed event.
            tables = [[event[v]] * count for v, count in enumerate(grid.entries)]
            return dict(common, status="requirements-satisfied", tables=tables)
        from pysat.solvers import Glucose4
        formula = grid
        if strategy == "blockers":
            if minimize_cuts:
                raise ValueError("cut minimization requires indexed-world cuts")
            formula = FiberSystem(grid, max_cuts, lambda: _tick(deadline))
            common["basis"] = "district-fibers"
            stats["solver_variables"] = formula.nvars
            stats["fiber_clauses"] = formula.size
        with Glucose4() as engine:
            for clause in formula.axioms():
                _tick(deadline)
                engine.add_clause(clause)
            cuts = []

            def add_cut(world, event):
                if len(cuts) >= max_cuts:
                    raise _Limit("cut limit")
                engine.add_clause(grid.cut(world, event))
                cuts.append([list(world), list(event)])
                stats["cuts"] += 1

            if strategy == "eager":
                missing = prod(case.cards)-len(grid.support)
                if missing*grid.world_count > max_cuts:
                    raise _Limit("cut limit")
                if missing:
                    for event in product(*(range(c) for c in case.cards)):
                        _tick(deadline)
                        if event not in grid.support:
                            for world in grid.worlds():
                                _tick(deadline)
                                add_cut(world, event)
            while stats["iterations"] < max_iterations:
                stats["iterations"] += 1
                if not _solve(engine, deadline):
                    if minimize_cuts:
                        cuts = _minimize_cuts(grid, cuts, deadline)
                        stats["retained_cuts"] = len(cuts)
                    proof = _refutation(formula, cuts, deadline, max_proof_literals)
                    if strategy == "blockers":
                        return dict(common, status="incompatible", proof=proof)
                    return dict(common, status="incompatible", cuts=cuts, proof=proof)
                tables = grid.decode(engine.get_model() or [])
                before = len(cuts)
                if strategy == "blockers":
                    if not formula.validates(tables, lambda: _tick(deadline)):
                        raise RuntimeError("district formula admitted a forbidden combination")
                else:
                    bad, checked, used = scan_worlds(grid, tables, batch_size=batch_size,
                                                     deadline=deadline, backend=scan_backend)
                    stats["scans"] += checked
                    stats["scan_backend"] = used
                    if bad and strategy == "eager":
                        raise RuntimeError("eager formula admitted a forbidden outcome")
                    for world, event in bad:
                        add_cut(world, event)
                if len(cuts) == before:
                    if not all(grid.evaluate(tables, w) == tuple(e)
                               for w, e in zip(grid.anchors, requirements)):
                        raise RuntimeError("candidate failed its anchor check")
                    status = "compatible" if requirements == case.events else "requirements-satisfied"
                    return dict(common, status=status, tables=tables)
            raise _Limit("iteration limit")
    except (_Limit, FiberBudget, TimeoutError) as exc:
        return dict(common, status="unknown", reason=str(exc))


def verify_decision(case, certificate, *, max_worlds=1_000_000, max_entries=1_000_000,
                    max_proof_literals=20_000_000, max_fiber_clauses=100_000):
    """Replay a conclusive result using Python only. Reject unknown and malformed evidence."""
    if type(certificate) is not dict or certificate.get("format") != FORMAT:
        return False
    if certificate.get("fingerprint") != case.fingerprint:
        return False
    mode = certificate.get("mode")
    status = certificate.get("status")
    if mode not in ("district", "fraser") or status not in ("compatible", "incompatible", "requirements-satisfied"):
        return False
    required = certificate.get("required")
    if "required" in certificate:
        if type(required) is not list or any(type(row) is not list for row in required):
            return False
        try:
            requirements = _requirements(case, required)
        except ValueError:
            return False
        if required != list(map(list, requirements)) or requirements == case.events:
            return False
    else:
        requirements = case.events
    if status == "compatible" and requirements != case.events:
        return False
    if status == "requirements-satisfied" and requirements == case.events:
        return False
    grid = Grid(case, mode, requirements)
    fibers = certificate.get("basis") == "district-fibers"
    if "basis" in certificate and not fibers:
        return False
    if (not fibers and grid.world_count > max_worlds or
            sum(grid.entries) > max_entries or grid.nvars >= 2**31-1):
        return False
    cards = certificate.get("source_cards")
    anchors = certificate.get("anchors")
    if (type(cards) is not list or any(type(c) is not int for c in cards) or
            cards != list(grid.source_cards) or type(anchors) is not list or
            len(anchors) != len(grid.anchors) or
            any(not _bounded_vector(a, cards) for a in anchors) or anchors != grid.anchors):
        return False
    formula = grid
    if fibers:
        if "cuts" in certificate or certificate.get("strategy") != "blockers":
            return False
        try:
            formula = FiberSystem(grid, max_fiber_clauses)
        except FiberBudget:
            return False
    if status == "incompatible":
        cuts, proof = ([] if fibers else certificate.get("cuts")), certificate.get("proof")
        if type(cuts) is not list or type(proof) is not list or any(type(c) is not list for c in proof):
            return False
        if sum(len(c)+1 for c in proof) + len(cuts)*(sum(grid.widths)+1) > max_proof_literals:
            return False
        return _check_refutation(formula, cuts, proof)
    tables = certificate.get("tables")
    if type(tables) is not list or len(tables) != len(grid.entries):
        return False
    for v, row in enumerate(tables):
        if (type(row) is not list or len(row) != grid.entries[v] or
                any(type(x) is not int or not 0 <= x < case.cards[v] for x in row)):
            return False
    if not all(grid.evaluate(tables, w) == tuple(e) for w, e in zip(anchors, requirements)):
        return False
    if fibers:
        return formula.validates(tables)
    return all(grid.evaluate(tables, w) in grid.support for w in grid.worlds())
