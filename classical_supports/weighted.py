"""Exact certificates for weighted Fraser obstructions with full anchors."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
import json
from math import factorial, isfinite, lcm, prod
from time import monotonic

from .anchors import _pattern
from ._cover_ir import factor_json
from ._decision_grid import Grid
from ._orbit_lp import _solve_equalities
from ._orbit_tables import OrbitLimit

_KIND = "weighted-anchors"
_LIMITS = {
    "max_tables": (262_144, 1_048_576),
    "max_worlds": (4_096, 16_384),
    "max_entries": (4_096, 16_384),
    "max_rows": (512, 2_048),
    "max_matrix_entries": (8_000_000, 20_000_000),
}


class _Limit(Exception):
    pass


def _tick(deadline):
    if deadline is not None and monotonic() >= deadline:
        raise _Limit("time limit")


def _deadline(time_limit):
    if time_limit is None:
        return None
    if type(time_limit) not in (int, float) or not isfinite(time_limit) or time_limit < 0:
        raise ValueError("time_limit must be finite and nonnegative")
    return monotonic() + time_limit


def _config(scope):
    if type(scope) is not dict or set(scope) != _LIMITS.keys():
        raise ValueError("invalid weighted scope")
    for key, (_, upper) in _LIMITS.items():
        if type(scope[key]) is not int or not 1 <= scope[key] <= upper:
            raise ValueError(f"{key} must be an integer from 1 through {upper}")
    return scope


def _anchors(case, anchors):
    if anchors is None:
        return case.events
    if type(anchors) not in (tuple, list) or not anchors:
        raise ValueError("anchors must be a nonempty list of full support outcomes")
    keys = tuple(_vector(event, len(case.cards)) for event in anchors)
    if len(set(keys)) != len(keys) or not set(keys) <= set(case.events):
        raise ValueError("anchors must be distinct full support outcomes")
    return tuple(sorted(keys))


def _vector(value, size):
    if (type(value) not in (tuple, list) or len(value) != size
            or any(type(component) is not int for component in value)):
        raise ValueError("expected an integer vector of the specified size")
    return tuple(value)


def _rational(value):
    if type(value) is not str or not 1 <= len(value) <= 128:
        raise ValueError("expected a bounded canonical rational string")
    if not all(c in "0123456789-/" for c in value):
        raise ValueError("expected a bounded canonical rational string")
    try:
        parsed = Fraction(value)
    except ZeroDivisionError as error:
        raise ValueError("expected a nonzero denominator") from error
    if str(parsed) != value:
        raise ValueError("expected a bounded canonical rational string")
    return parsed


def _atom(event, cards):
    index = 0
    for value, card in zip(event, cards, strict=True):
        index = index * card + value
    return index


class _Tables:
    """Mixed-radix anchored response tables and their integer occurrence counts."""

    def __init__(self, case, anchors, scope, deadline):
        _tick(deadline)
        grid = self.grid = Grid(case, "fraser", anchors)
        if grid.world_count > scope["max_worlds"]:
            raise _Limit("source-world limit")
        if sum(grid.entries) > scope["max_entries"]:
            raise _Limit("response-entry limit")
        atom_count = prod(case.cards)
        if atom_count > 1_000_000:
            raise _Limit("observed-outcome limit")

        self.offsets = []
        self.base = []
        self.free = []
        self.radices = []
        for v, (size, card) in enumerate(zip(grid.entries, case.cards, strict=True)):
            offset = len(self.base)
            self.offsets.append(offset)
            self.base.extend([0] * size)
            fixed = {}
            for world, event in zip(grid.anchors, anchors, strict=True):
                fixed[grid.slot(v, world, event)] = event[v]
            for slot in range(size):
                pos = offset + slot
                if slot in fixed:
                    self.base[pos] = fixed[slot]
                elif card > 1:
                    self.free.append(pos)
                    self.radices.append(card)
        self.table_count = prod(self.radices)
        if self.table_count > scope["max_tables"]:
            raise _Limit("anchored table limit")

        support = set(case.events)
        forbidden_count = atom_count - len(support)
        placements = {}
        for world in grid.worlds():
            _tick(deadline)
            pattern = _pattern(world)
            if len(set(pattern)) > 1:
                placements.setdefault(pattern, []).append(world)
        row_count = len(placements) * forbidden_count
        if not row_count:
            raise _Limit("no off-diagonal forbidden rows")
        if row_count > scope["max_rows"]:
            raise _Limit("forbidden-row limit")
        if self.table_count * row_count > scope["max_matrix_entries"]:
            raise _Limit("incidence-size limit")
        off_diagonal = sum(map(len, placements.values()))
        if self.table_count * off_diagonal * len(case.cards) > 100_000_000:
            raise _Limit("response-evaluation limit")
        forbidden = tuple(event for event in product(*(range(c) for c in case.cards))
                          if event not in support)
        self.rows = tuple((pattern, event) for pattern in sorted(placements) for event in forbidden)
        self.row_index = {row: i for i, row in enumerate(self.rows)}
        self.multiplicity = tuple(len(placements[pattern]) for pattern, _ in self.rows)
        self.worlds = tuple((world, group * len(forbidden))
                            for group, pattern in enumerate(sorted(placements))
                            for world in placements[pattern])
        self.atom_rows = [-1] * atom_count
        for i, event in enumerate(forbidden):
            self.atom_rows[_atom(event, case.cards)] = i

    def counts(self, table_id):
        values = self.base.copy()
        for position, card in zip(reversed(self.free), reversed(self.radices), strict=True):
            table_id, values[position] = divmod(table_id, card)
        tables = [values[start:start + count]
                  for start, count in zip(self.offsets, self.grid.entries, strict=True)]
        counts = [0] * len(self.rows)
        for world, offset in self.worlds:
            atom = _atom(self.grid.evaluate(tables, world), self.grid.case.cards)
            column = self.atom_rows[atom]
            if column >= 0:
                counts[offset + column] += 1
        return tuple(counts)

    def batches(self, deadline, np):
        if np is None:
            for i in range(self.table_count):
                _tick(deadline)
                yield i, (self.counts(i),)
            return

        case = self.grid.case
        width = len(self.base) + len(self.rows) + 3 * len(case.cards)
        chunk = max(1, min(4096, 1_048_576 // width))
        atom_rows = np.array(self.atom_rows, dtype=np.int32)
        for start in range(0, self.table_count, chunk):
            _tick(deadline)
            stop = min(start + chunk, self.table_count)
            indexes = np.arange(stop - start)
            quotient = np.arange(start, stop, dtype=np.int64)
            tables = np.tile(self.base, (stop - start, 1))
            for position, card in zip(reversed(self.free), reversed(self.radices), strict=True):
                quotient, tables[:, position] = np.divmod(quotient, card)
            counts = np.zeros((stop - start, len(self.rows)), dtype=np.uint16)
            for world, offset in self.worlds:
                values = [None] * len(case.cards)
                for v in case.topological:
                    slot = self.grid.slot(v, world, values)
                    values[v] = tables[indexes, self.offsets[v] + slot]
                atoms = np.zeros(stop - start, dtype=np.int64)
                for values_v, card in zip(values, case.cards, strict=True):
                    atoms = atoms * card + values_v
                columns = atom_rows[atoms]
                hits = columns >= 0
                counts[indexes[hits], offset + columns[hits]] += 1
            yield start, counts

    def profiles(self, deadline, np):
        if np is None:
            first = {}
            for start, batch in self.batches(deadline, np):
                first.setdefault(batch[0], start)
            return tuple(first), tuple(first.values())
        full = np.empty((self.table_count, len(self.rows)), dtype=np.uint16)
        for start, batch in self.batches(deadline, np):
            full[start:start + len(batch)] = batch
        _tick(deadline)
        profiles, first = np.unique(full, axis=0, return_index=True)
        _tick(deadline)
        return profiles, first


def _numpy():
    try:
        import numpy
    except ImportError:
        return None
    return numpy


def _integer_score(charges, mult):
    active = tuple((i, c / mult[i]) for i, c in enumerate(charges) if c)
    scale = lcm(*(value.denominator for _, value in active))
    if scale.bit_length() > 512:
        raise _Limit("exact scoring denominator limit")
    return tuple(i for i, _ in active), tuple(int(c * scale) for _, c in active), scale


def _min_score(batches, charges, mult, deadline, np):
    indices, weights, scale = _integer_score(charges, mult)
    if not weights:
        return Fraction(0)
    safe = np is not None and sum(w * mult[i] for i, w in zip(indices, weights, strict=True)) < 2**63
    minimum = None
    for batch in batches:
        _tick(deadline)
        if safe:
            score = int((batch[:, indices] @ np.asarray(weights, dtype=np.int64)).min())
        else:
            score = min(sum(int(row[i]) * weight for i, weight in zip(indices, weights, strict=True))
                        for row in batch)
        minimum = score if minimum is None else min(minimum, score)
    return Fraction(minimum, scale)


def _inequality(anchors, rows, charges, rho):
    def factors(events):
        return factor_json(tuple(tuple(enumerate(event)) for event in events))

    result = {}
    for (_, event), c in zip(rows, charges, strict=True):
        if c:
            result[event] = result.get(event, Fraction(0)) + c
    denominator = factorial(len(anchors)) * rho
    return {"lhs": [["1", factors(anchors)]],
            "rhs": [[str(c / denominator), factors((event,))] for event, c in sorted(result.items())]}


def _recover_mix(profiles, representatives, weights, charges, mult, rho, deadline):
    """Recover table prices and check the whole row-wise upper certificate."""
    active = tuple(i for i, value in enumerate(weights) if value > 1e-10)
    if not active or len(active) > len(mult) + 1:
        return None

    def valid(candidate):
        return (candidate is not None and all(x >= 0 for x in candidate)
                and sum(candidate) == 1
                and all(sum(Fraction(int(profiles[i, j]), m) * x
                            for i, x in zip(active, candidate, strict=True)) <= rho
                        for j, m in enumerate(mult)))

    candidate = [Fraction(float(weights[i])).limit_denominator(1_000_000) for i in active]
    total = sum(candidate)
    candidate = tuple(x / total for x in candidate) if total else None
    if not valid(candidate):
        _tick(deadline)
        equations = [((1,) * len(active), 1)]
        equations.extend(
            (tuple(Fraction(int(profiles[i, j]), mult[j]) for i in active), rho)
            for j, charge in enumerate(charges) if charge
        )
        candidate = _solve_equalities(equations, len(active), deadline)
        if not valid(candidate):
            return None
    return sorted((int(representatives[i]), str(x)) for i, x in zip(active, candidate, strict=True) if x)


def _search_lp(profiles, mult, deadline, np, linprog):
    rows = len(mult)
    objective = np.zeros(rows + 1)
    objective[-1] = -1
    retained = set(map(int, profiles.argmin(axis=0)))
    retained.add(int(profiles.sum(axis=1).argmin()))
    denominators = np.asarray(mult)
    # The all-table check after discovery is integer exact. This loop only
    # avoids presenting HiGHS with constraints that its current charges satisfy.
    for _ in range(128):
        _tick(deadline)
        sites = np.array(sorted(retained))
        n = len(sites)
        matrix = np.empty((n + 1, rows + 1))
        matrix[:n, :rows] = -profiles[sites].astype(np.float64) / denominators
        matrix[:n, -1] = 1
        matrix[n, :] = 1
        matrix[n, -1] = 0
        rhs = np.zeros(n + 1)
        rhs[-1] = 1
        options = {} if deadline is None else {"time_limit": max(0.0, deadline - monotonic())}
        result = linprog(objective, A_ub=matrix, b_ub=rhs, bounds=(0, None), method="highs", options=options)
        if not result.success:
            return None, None
        scores = np.einsum("ij,j->i", profiles, result.x[:rows] / denominators)
        scores[sites] = np.inf
        candidates = np.flatnonzero(scores < result.x[-1] - 1e-9)
        if not len(candidates):
            return sites, result
        if len(candidates) > 32:
            candidates = candidates[np.argpartition(scores[candidates], 31)[:32]]
        retained.update(map(int, candidates))
    return sites, result

def _optimize(profiles, representatives, mult, baseline, baseline_floor, deadline, np):
    if np is None:
        return baseline, baseline_floor, None
    try:
        from scipy.optimize import linprog
    except ImportError:
        return baseline, baseline_floor, None
    retained, result = _search_lp(profiles, mult, deadline, np, linprog)
    if result is None:
        return baseline, baseline_floor, None
    subset = profiles[retained]
    n, rows = subset.shape

    best, floor = baseline, baseline_floor
    numeric = tuple(Fraction(float(x)).limit_denominator(1_000_000) for x in result.x[:rows])
    scale = max(Fraction(1), sum(numeric))
    numeric = tuple(x / scale for x in numeric)
    options = [numeric]
    active = tuple(i for i, x in enumerate(result.x[:rows]) if x > 1e-10)
    tight = np.flatnonzero(result.ineqlin.residual[:n] <= 1e-8)
    if active and result.ineqlin.residual[-1] <= 1e-8:
        def equalities():
            yield (1,) * len(active) + (0,), 1
            for i in tight:
                _tick(deadline)
                yield tuple(Fraction(int(subset[i, j]), mult[j]) for j in active) + (-1,), 0

        solution = _solve_equalities(equalities(), len(active) + 1, deadline)
        if solution is not None:
            exact = dict(zip(active, solution[:-1], strict=True))
            options.append(tuple(exact.get(j, Fraction(0)) for j in range(rows)))

    for charges in options:
        if min(charges) < 0 or sum(charges) > 1 or any(len(str(x)) > 128 for x in charges):
            continue
        try:
            actual = _min_score((profiles,), charges, mult, deadline, np)
        except _Limit:
            continue
        if actual > floor and len(str(actual)) <= 128:
            best, floor = charges, actual
    try:
        mixture = _recover_mix(subset, representatives[retained], -result.ineqlin.marginals[:n],
                               best, mult, floor, deadline)
    except (_Limit, OrbitLimit, MemoryError):
        mixture = None  # The exact floor was already checked independently.
    if mixture and any(len(x) > 128 for _, x in mixture):
        mixture = None
    return best, floor, mixture


def discover_weighted_cover(
    case, *, anchors=None, max_tables=262_144, max_worlds=4_096, max_entries=4_096,
    max_rows=512, max_matrix_entries=8_000_000, time_limit=None,
):
    """Optimize full-anchor occurrence charges within a bounded table space."""
    scope = _config({"max_tables": max_tables, "max_worlds": max_worlds, "max_entries": max_entries,
                     "max_rows": max_rows, "max_matrix_entries": max_matrix_entries})
    deadline = _deadline(time_limit)
    anchors = _anchors(case, anchors)
    result = {"kind": _KIND, "version": 1, "case_fingerprint": case.fingerprint,
              "anchors": [list(event) for event in anchors], "scope": scope}
    try:
        model = _Tables(case, anchors, scope, deadline)
        np = _numpy()
        profiles, representatives = model.profiles(deadline, np)
        budget = sum(model.multiplicity)
        baseline = tuple(Fraction(m, budget) for m in model.multiplicity)
        rho = _min_score((profiles,), baseline, model.multiplicity, deadline, np)
        if not rho:
            raise _Limit("an anchored table avoids all forbidden outcomes")
    except (_Limit, MemoryError) as error:
        return result | {"status": "unknown", "reason": str(error) or "memory limit"}

    charges, mixture = baseline, None
    try:
        charges, rho, mixture = _optimize(profiles, representatives, model.multiplicity,
                                          baseline, rho, deadline, np)
    except (_Limit, OrbitLimit, MemoryError):
        pass  # The previously enumerated equal-occurrence witness stays valid.
    return result | {
        "status": "witness", "rho": str(rho), "optimal": mixture is not None,
        "mixture": [[i, x] for i, x in mixture] if mixture is not None else [],
        "charges": [{"pattern": list(pattern), "event": list(event), "weight": str(c)}
                    for (pattern, event), c in zip(model.rows, charges, strict=True) if c],
        "inequality": _inequality(anchors, model.rows, charges, rho),
    }


def _check_mix(model, mixture, rho, deadline):
    if type(mixture) is not list or not 1 <= len(mixture) <= len(model.rows) + 1:
        return False
    charges = [Fraction(0)] * len(model.rows)
    total = Fraction(0)
    previous = -1
    for item in mixture:
        _tick(deadline)
        if type(item) is not list or len(item) != 2:
            return False
        index, value = item
        if type(index) is not int or not previous < index < model.table_count:
            return False
        weight = _rational(value)
        if weight <= 0:
            return False
        total += weight
        previous = index
        for j, count in enumerate(model.counts(index)):
            charges[j] += count * weight
    return total == 1 and all(c <= rho * m for c, m in zip(charges, model.multiplicity, strict=True))


def verify_weighted_cover(case, cert, *, time_limit=None):
    """Check certificate syntax, exact coverage, its observable lift and any optimum."""
    deadline = _deadline(time_limit)
    if (type(cert) is not dict or cert.get("kind") != _KIND or cert.get("status") != "witness"
            or type(cert.get("version")) is not int or cert["version"] != 1
            or cert.get("case_fingerprint") != case.fingerprint):
        return False
    try:
        scope = _config(cert["scope"])
        anchors = _anchors(case, cert["anchors"])
        if cert["anchors"] != [list(event) for event in anchors]:
            return False
        model = _Tables(case, anchors, scope, deadline)
        charges = [Fraction(0)] * len(model.rows)
        data = cert["charges"]
        if type(data) is not list or not 1 <= len(data) <= len(charges):
            return False
        previous = -1
        for row in data:
            _tick(deadline)
            if type(row) is not dict or set(row) != {"pattern", "event", "weight"}:
                return False
            pattern = _vector(row["pattern"], len(case.sources))
            event = _vector(row["event"], len(case.variables))
            index = model.row_index[pattern, event]
            weight = _rational(row["weight"])
            if weight <= 0 or index <= previous:
                return False
            charges[index] = weight
            previous = index
        rho = _rational(cert["rho"])
        if not 0 < rho <= sum(charges) <= 1:
            return False
        expected = _inequality(anchors, model.rows, charges, rho)
        if json.dumps(cert["inequality"], sort_keys=True) != json.dumps(expected, sort_keys=True):
            return False
        if type(cert["optimal"]) is not bool or type(cert["mixture"]) is not list:
            return False
        if cert["optimal"]:
            if not _check_mix(model, cert["mixture"], rho, deadline):
                return False
        elif cert["mixture"]:
            return False
        np = _numpy()
        batches = (batch for _, batch in model.batches(deadline, np))
        return _min_score(batches, charges, model.multiplicity, deadline, np) >= rho
    except (_Limit, MemoryError, ValueError, TypeError, KeyError, OverflowError, RecursionError):
        return False
