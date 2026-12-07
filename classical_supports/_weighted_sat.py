"""Exact Boolean counterexample queries for a fixed-anchor weighted Fraser score."""

from fractions import Fraction
from functools import cache
from math import gcd, lcm

from ._decision_rup import RupChecker, split_proof
from .decision import _Limit, _solve, _tick


def challenge(model, charges, rho, deadline, maximum):
    """Encode existence of an anchored table of score strictly below rho."""
    grid = model.grid
    clauses = []
    variables = grid.nvars + 1
    true = variables

    def append(*literals):
        if len(clauses) >= maximum:
            raise _Limit("weighted SAT clause limit")
        clauses.append(list(literals))

    for clause in grid.axioms():
        _tick(deadline)
        append(*clause)
    fixed = {clause[0] for clause in clauses if len(clause) == 1}
    append(true)

    @cache
    def conjunction(literals):
        nonlocal variables
        if -true in literals or any(-v in fixed for v in literals):
            return -true
        args = tuple(dict.fromkeys(v for v in literals if v != true and v not in fixed))
        if len(args) <= 1:
            return args[0] if args else true
        if any(-v in args for v in args):
            return -true
        variables += 1
        gate = variables
        for arg in args:
            append(-gate, arg)
        append(gate, *(-arg for arg in args))
        return gate

    def both(*values):
        return conjunction(values)

    def either(*values):
        return -both(*(-v for v in values))

    def xor(a, b):
        return either(both(a, -b), both(-a, b))

    occurrence_weights = tuple(c / m for c, m in zip(charges, model.multiplicity, strict=True))
    scale = lcm(rho.denominator, *(w.denominator for w in occurrence_weights))
    if scale.bit_length() > 512:
        raise _Limit("exact scoring denominator limit")
    bound = int(rho * scale) - 1
    integer_weights = tuple(int(w * scale) for w in occurrence_weights)
    terms = {}
    row_count = len(model.forbidden)
    for world, offset in model.worlds:
        _tick(deadline)
        for index in range(row_count):
            weight = integer_weights[offset + index]
            if weight:
                term = conjunction(tuple(-lit for lit in grid.cut(world, model.forbidden[index])))
                if term == true:
                    bound -= weight
                elif term != -true:
                    terms[term] = terms.get(term, 0) + weight

    common = gcd(*terms.values()) or 1
    bound //= common
    weights = [(lit, weight // common) for lit, weight in terms.items()]
    maximum_score = sum(weight for _, weight in weights)
    if bound < 0:
        append()
    elif bound < maximum_score and bound < 64:
        # Track each threshold from one through bound+1.
        above = [-true] * (bound + 1)
        for lit, weight in weights:
            _tick(deadline)
            above = [either(old, both(lit, above[i - weight] if i >= weight else true))
                     for i, old in enumerate(above)]
        append(-above[-1])
    elif bound < maximum_score:
        bits = [-true] * maximum_score.bit_length()
        for lit, weight in weights:
            _tick(deadline)
            carry = -true
            for i, a in enumerate(bits):
                b = lit if weight & (1 << i) else -true
                if b == carry == -true:
                    continue
                partial = xor(a, b)
                bits[i] = xor(partial, carry)
                carry = either(both(a, b), both(partial, carry))
        accepted = true
        for i, bit in enumerate(bits):
            accepted = either(-bit, accepted) if bound & (1 << i) else both(-bit, accepted)
        append(accepted)
    return clauses, variables


def _recorded_proof(clauses, variables, proof, deadline, maximum):
    if type(proof) is not list or not proof or proof[-1] != [] or len(proof) > maximum:
        return False
    checker = RupChecker(variables)
    for clause in clauses:
        _tick(deadline)
        checker.add(clause)
    remaining = maximum
    for clause in proof:
        _tick(deadline)
        if type(clause) is not list:
            return False
        remaining -= len(clause) + 1
        if remaining < 0 or not all(type(lit) is int and 1 <= abs(lit) <= variables for lit in clause):
            return False
        if not checker.accepts(clause):
            return False
        checker.add(clause)
    return True


def separate(model, charges, rho, deadline, limits):
    """Return an exact counterexample ID or a replayed RUP proof."""
    from pysat.solvers import Glucose4

    clauses, variables = challenge(model, charges, rho, deadline, limits["max_clauses"])
    maximum = limits["max_proof_literals"]
    with Glucose4(bootstrap_with=clauses, with_proof=True) as solver:
        if _solve(solver, deadline):
            index = model.encode(solver.get_model())
            intrinsic = sum((Fraction(n, m) * c for n, m, c in
                             zip(model.counts(index), model.multiplicity, charges, strict=True)), Fraction(0))
            if intrinsic >= rho:
                raise ValueError("weighted SAT and response-table evaluations disagree")
            return index, None
        proof = []
        remaining = maximum
        for line in solver.get_proof():
            _tick(deadline)
            if line.startswith("d "):
                continue
            values = [int(x) for x in line.split()]
            if not values or values[-1]:
                raise ValueError("malformed native SAT proof")
            remaining -= len(values)
            if remaining < 0:
                raise _Limit("weighted SAT proof literal limit")
            proof.append(values[:-1])
    if not proof or proof[-1]:
        proof.append([])
    if not _recorded_proof(clauses, variables, proof, deadline, maximum):
        proof = split_proof(clauses, variables, maximum, check=lambda: _tick(deadline),
                            limit_error=lambda: _Limit("weighted SAT proof literal limit"))
    return None, proof


def verify(model, charges, rho, proof, deadline, limits):
    clauses, variables = challenge(model, charges, rho, deadline, limits["max_clauses"])
    return _recorded_proof(clauses, variables, proof, deadline, limits["max_proof_literals"])
