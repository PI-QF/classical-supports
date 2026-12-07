"""Fit and replay a nonnegative fractional cover on a finite indexed pool."""

from array import array
from collections import defaultdict, OrderedDict
from fractions import Fraction
from hashlib import sha256
import json
from math import isfinite
from time import monotonic

from .layout import encode_event, encode_site, factor_json
from ..decision import _Limit, _tick
from ..probability import distribution, rational, term_evaluator
from . import _fitting_exact as exact
from .problem import CoverProblem, ProblemLimit
from .receipt import FORMAT

_BOUNDS = {
    "max_assignments": (65_536, 1_000_000),
    "max_matrix_entries": (4_000_000, 20_000_000),
    "max_incidence_work": (20_000_000, 100_000_000),
    "max_iterations": (128, 4_096),
    "max_clauses": (500_000, 2_000_000),
    "max_proof_literals": (2_000_000, 10_000_000),
}
_SCOPE = "fixed-root-and-pool"
_INCIDENCE_CACHE = OrderedDict()
_CACHE_CELLS = 2_000_000


def _caps(options, *, replay=False):
    if replay and (type(options) is not dict or options.keys() != _BOUNDS.keys()):
        raise ValueError("invalid fractional fitting limits")
    limits = {}
    for name, (default, upper) in _BOUNDS.items():
        value = options.get(name, default)
        minimum = int(name in ("max_clauses", "max_proof_literals"))
        if type(value) is not int or not minimum <= value <= upper:
            raise ValueError(f"{name} must be an integer in [{minimum},{upper}]")
        limits[name] = value
    return limits


def _profile(problem, values):
    return (tuple(values), tuple(problem.counts(row, values) for row in problem.rows),
            problem.counts(problem.root, values))


def _representatives(problem, limit, deadline, tick_work):
    """Average-row incidence is constant on each source-label orbit of a cell."""
    actions = problem.actions
    seen = set()
    for cell in problem.cells(max_assignments=limit):
        _tick(deadline)
        tick_work(1)
        if len(actions) > 1:
            if cell in seen:
                continue
            tick_work(len(actions) * len(cell))
            seen.update(tuple(cell[i] for i in action) for action in actions)
        needed = problem.counts(problem.root, cell)
        if needed:
            yield cell, needed


def _enumerate(problem, limits, deadline, *, cache_key=None):
    profiles = {}
    size = len(problem.rows) + 1
    if cache_key is not None:
        cached = _INCIDENCE_CACHE.get(cache_key)
        if cached is not None:
            _INCIDENCE_CACHE.move_to_end(cache_key)
            return cached[0]
    work = 0

    def tick_work(amount):
        nonlocal work
        work += amount
        if work > limits["max_incidence_work"]:
            raise _Limit("fractional incidence work limit")

    try:
        cells = []
        for cell in _representatives(problem, limits["max_assignments"], deadline, tick_work):
            if (len(cells) + 1) * size > limits["max_matrix_entries"]:
                raise _Limit("fractional incidence matrix limit")
            if not problem.rows:
                values, needed = cell
                return ((values, (), needed),)
            tick_work(len(cell[0]))
            cells.append(cell)
    except ProblemLimit as error:
        raise _Limit(str(error)) from error
    if not cells:
        return ()
    # Bit sets record exactly which retained tables contain each literal.
    buffers = {}
    byte_count = (len(cells) + 7) // 8
    for i, (values, _) in enumerate(cells):
        _tick(deadline)
        tick_work(len(values))
        for literal in enumerate(values):
            data = buffers.get(literal)
            if data is None:
                data = buffers[literal] = bytearray(byte_count)
            data[i >> 3] |= 1 << (i & 7)
    index = {literal: int.from_bytes(data, "little") for literal, data in buffers.items()}
    full = (1 << len(cells)) - 1
    columns = []
    for row in problem.rows:
        _tick(deadline)
        column = array("I", [0]) * len(cells)
        for image in row.images:
            _tick(deadline)
            matches = full
            for literal in image:
                matches &= index.get(literal, 0)
            tick_work(len(image) + matches.bit_count())
            while matches:
                bit = matches & -matches
                column[bit.bit_length() - 1] += 1
                matches ^= bit
        columns.append(column)
    for i, (values, needed) in enumerate(cells):
        _tick(deadline)
        counts = tuple(column[i] for column in columns)
        profiles.setdefault((counts, needed), (values, counts, needed))
    result = tuple(profiles.values())
    area = len(result) * size
    if cache_key is not None and area <= _CACHE_CELLS:
        while _INCIDENCE_CACHE and (
            len(_INCIDENCE_CACHE) >= 4 or area + sum(entry[1] for entry in _INCIDENCE_CACHE.values()) > _CACHE_CELLS
        ):
            _INCIDENCE_CACHE.popitem(last=False)
        _INCIDENCE_CACHE[cache_key] = (result, area)
    return result


def _objective(weights, costs):
    return sum((weight * cost for weight, cost in zip(weights, costs, strict=True)), Fraction(0))


def _costs(problem, price, deadline):
    costs = []
    for row in problem.rows:
        _tick(deadline)
        costs.append(price(row.term))
    return tuple(costs)


def _greedy(profiles, costs, widths, root_width, deadline):
    """Produce an exact feasible incumbent before calling a numerical solver."""
    weights = {}
    for _, counts, needed in profiles:
        _tick(deadline)
        missing = Fraction(needed, root_width) - sum(value * Fraction(counts[j], widths[j])
                                                       for j, value in weights.items())
        if missing <= 0:
            continue
        row = min((j for j, n in enumerate(counts) if n),
                  key=lambda j: costs[j] * widths[j] / counts[j], default=None)
        if row is None:
            return None
        weights[row] = weights.get(row, Fraction(0)) + missing * widths[row] / counts[row]
    return tuple(weights.get(j, Fraction(0)) for j in range(len(costs)))


def _lp(profiles, costs, widths, root_width, deadline):
    import numpy as np
    from scipy.optimize import linprog

    _tick(deadline)
    matrix = np.asarray([counts for _, counts, _ in profiles], dtype=np.float64)
    matrix /= -np.asarray(widths, dtype=np.float64)
    rhs = [-needed / root_width for _, _, needed in profiles]
    options = {} if deadline is None else {"time_limit": max(0.0, deadline - monotonic())}
    result = linprog(list(map(float, costs)), A_ub=matrix, b_ub=rhs,
                     bounds=(0, None), method="highs", options=options)
    _tick(deadline)
    return result if result.success else None


def _fit_enumerated(problem, costs, widths, root_width, caps, deadline, cache_key):
    profiles = _enumerate(problem, caps, deadline, cache_key=cache_key)
    incumbent = _greedy(profiles, costs, widths, root_width, deadline)
    if incumbent is None:
        return None
    try:
        exact.score_vector(incumbent, widths, root_width)
    except _Limit:
        incumbent = tuple(map(Fraction, widths))
    prices = None
    try:
        if _objective(incumbent, costs) == 0:
            prices = []
        else:
            result = _lp(profiles, costs, widths, root_width, deadline)
            if result is not None:
                weights = exact.primal(result, profiles, costs, widths, root_width, deadline)
                if weights is not None and _objective(weights, costs) <= _objective(incumbent, costs):
                    incumbent = weights
                prices = exact.dual(result, profiles, incumbent, costs, widths, root_width, deadline)
    except (_Limit, ImportError, MemoryError):
        pass
    return incumbent, None, prices


def _sat_query(problem, weights, caps, deadline):
    from .separation import separate

    values, proof = separate(
        problem, weights, deadline=deadline, max_clauses=caps["max_clauses"],
        max_proof_literals=caps["max_proof_literals"],
    )
    if values is None:
        if proof is None:
            raise RuntimeError("fractional SAT search returned no checked evidence")
        return None, proof
    if not problem.valid_cell(tuple(values)):
        raise RuntimeError("fractional SAT search returned an inconsistent response assignment")
    profile = _profile(problem, values)
    widths = tuple(len(row.images) for row in problem.rows)
    if exact.covers_profiles((profile,), weights, widths, len(problem.root.images), deadline):
        raise RuntimeError("fractional SAT counterexample does not violate the exact cover")
    return profile, None


def _fit_sat(problem, costs, widths, root_width, caps, deadline, _cache_key):
    # A covered table contributes at least one integer hit under these weights.
    # Any counterexample to them therefore has positive demand and no possible RHS hit.
    baseline = tuple(map(Fraction, widths))
    counterexample, incumbent_proof = _sat_query(problem, baseline, caps, deadline)
    if counterexample is not None:
        return None
    incumbent = baseline
    prices = None
    profiles = {}
    try:
        for _ in range(caps["max_iterations"]):
            _tick(deadline)
            if _objective(incumbent, costs) == 0:
                prices = []
                break
            retained = tuple(profiles.values())
            result = _lp(retained, costs, widths, root_width, deadline) if retained else None
            if result is not None:
                current = exact.primal(result, retained, costs, widths, root_width, deadline)
                if current is None:
                    break
                prices = exact.dual(result, retained, incumbent, costs, widths, root_width, deadline)
                if prices is not None:
                    break
            elif not retained:
                current = tuple(Fraction(0) for _ in widths)
            else:
                break
            counterexample, proof = _sat_query(problem, current, caps, deadline)
            if counterexample is None:
                if _objective(current, costs) <= _objective(incumbent, costs):
                    incumbent, incumbent_proof = current, proof
                if _objective(incumbent, costs) == 0:
                    prices = []
                elif result is not None:
                    prices = exact.dual(result, retained, incumbent, costs, widths, root_width, deadline)
                break
            _, counts, needed = counterexample
            key = counts, needed
            if key in profiles:
                raise RuntimeError("a retained profile violated the master problem")
            if ((len(profiles) + 1) * (len(widths) + 1) > caps["max_matrix_entries"]
                    or len(profiles) + 1 > caps["max_assignments"]):
                break
            profiles[key] = counterexample
    except (_Limit, ImportError, MemoryError):
        pass
    return incumbent, incumbent_proof, prices


def _inequality(problem, weights):
    combined = defaultdict(Fraction)
    for row, weight in zip(problem.rows, weights, strict=True):
        if weight:
            combined[row.term] += weight
    return {"lhs": [["1", factor_json(problem.root.term)]],
            "rhs": [[str(value), factor_json(term)] for term, value in sorted(combined.items())]}


def _pool_hash(problem, deadline=None):
    def record(row):
        return (encode_event(row.event), factor_json(row.term), row.images,
                [[encode_site(site) for site in group] for group in row.blocks])
    digest = sha256()
    digest.update(json.dumps(record(problem.root), separators=(",", ":")).encode())
    for row in problem.rows:
        _tick(deadline)
        digest.update(b"\0")
        digest.update(json.dumps(record(row), separators=(",", ":")).encode())
    return digest.hexdigest()


def fit_cover(problem, masses, *, backend="auto", limits=None, deadline=None):
    """Return an exact cover, with a dual optimality proof when recovered.

    The returned candidate is independent of the surrounding witness goal. A
    feasible cover can have zero or negative gap at the requested law.
    """
    caps = _caps({} if limits is None else limits)
    backend = "enumerate" if backend == "enum" else backend
    if backend not in ("auto", "enumerate", "sat"):
        raise ValueError("fractional backend must be auto, enumerate or sat")
    if deadline is not None and (type(deadline) not in (int, float) or not isfinite(deadline)):
        raise ValueError("deadline must be a finite monotonic timestamp")
    _tick(deadline)
    masses = distribution(problem.case, masses)
    price = term_evaluator(problem.case, masses)
    costs = _costs(problem, price, deadline)
    widths = tuple(len(row.images) for row in problem.rows)
    root_width = len(problem.root.images)
    geometry = problem.to_json()
    pool_hash = _pool_hash(problem, deadline)
    cache_key = (problem.case.fingerprint, json.dumps(geometry, sort_keys=True), pool_hash,
                 caps["max_assignments"], caps["max_matrix_entries"], caps["max_incidence_work"])
    choices = ("enumerate", "sat") if backend == "auto" else (backend,)
    for backend in choices:
        fit = _fit_enumerated if backend == "enumerate" else _fit_sat
        try:
            result = fit(problem, costs, widths, root_width, caps, deadline, cache_key)
        except (MemoryError, _Limit) as error:
            if backend != choices[-1]:
                continue
            if isinstance(error, MemoryError):
                raise _Limit("fractional memory limit") from error
            raise
        break
    if result is None:
        return None
    weights, proof, prices = result
    lhs = price(problem.root.term)
    rhs = _objective(weights, costs)
    evidence = {
        "backend": backend, "geometry": geometry, "pool_sha256": pool_hash,
        "limits": caps, "weights": [[j, str(w)] for j, w in enumerate(weights) if w],
        "optimality": None if prices is None else {
            "scope": _SCOPE, "prices": [[cell, value] for cell, value in prices],
        },
    }
    if backend == "sat":
        evidence["rup"] = proof
    try:
        return {"inequality": _inequality(problem, weights),
                "target": list(map(str, masses)), "lhs": str(lhs), "rhs": str(rhs), "gap": str(lhs - rhs),
                "optimal": prices is not None, "evidence": evidence}
    except ValueError as error:
        raise _Limit("fractional rational output limit") from error


def _parse_rational(value):
    if type(value) is not str or not 1 <= len(value) <= 4096:
        raise ValueError("invalid fractional proof coefficient")
    exact_value = rational(value)
    if str(exact_value) != value:
        raise ValueError("noncanonical fractional proof coefficient")
    return exact_value


def _weights(raw, size):
    if type(raw) is not list or len(raw) > size:
        raise ValueError("invalid fractional weights")
    result = [Fraction(0)] * size
    previous = -1
    for pair in raw:
        if type(pair) is not list or len(pair) != 2:
            raise ValueError("invalid fractional weights")
        j, value = pair
        if type(j) is not int or not previous < j < size:
            raise ValueError("invalid fractional row index")
        result[j] = _parse_rational(value)
        if result[j] <= 0:
            raise ValueError("expected positive active coefficient")
        previous = j
    return tuple(result)


def _verify_prices(problem, evidence, costs, objective, widths, root_width, caps, deadline):
    if (type(evidence) is not dict or set(evidence) != {"scope", "prices"}
            or evidence["scope"] != _SCOPE or type(evidence["prices"]) is not list):
        return False
    raw = evidence["prices"]
    if (len(raw) > caps["max_assignments"]
            or len(raw) * (len(widths) + 1) > caps["max_matrix_entries"]):
        return False
    previous = None
    profiles, prices = [], []
    for pair in raw:
        _tick(deadline)
        if type(pair) is not list or len(pair) != 2 or type(pair[0]) is not list:
            return False
        values, written = pair
        values = tuple(values)
        if (previous is not None and values <= previous) or not problem.valid_cell(values):
            return False
        profile = _profile(problem, values)
        price = _parse_rational(written)
        if not profile[-1] or price <= 0:
            return False
        profiles.append(profile)
        prices.append(price)
        previous = values
    return exact.dual_bound(profiles, prices, costs, widths, root_width, deadline) == objective


def verify_fractional(case, receipt, *, deadline=None):
    """Verify the indexed proof and rebuild its polynomial using only the standard library."""
    try:
        _tick(deadline)
        if (type(receipt) is not dict or receipt["format"] != FORMAT
                or receipt["method"] != "fractional" or receipt["status"] != "witness"
                or receipt["fingerprint"] != case.fingerprint or type(receipt["optimal"]) is not bool):
            return False
        evidence = receipt["evidence"]
        if type(evidence) is not dict:
            return False
        backend = evidence["backend"]
        fields = {"backend", "geometry", "pool_sha256", "limits", "weights", "optimality"}
        if backend not in ("enumerate", "sat") or set(evidence) != fields | ({"rup"} if backend == "sat" else set()):
            return False
        caps = _caps(evidence["limits"], replay=True)
        problem = CoverProblem.from_json(case, evidence["geometry"], deadline=deadline)
        if evidence["pool_sha256"] != _pool_hash(problem, deadline):
            return False
        weights = _weights(evidence["weights"], len(problem.rows))
        widths = tuple(len(row.images) for row in problem.rows)
        root_width = len(problem.root.images)
        if backend == "enumerate":
            profiles = _enumerate(problem, caps, deadline)
            if not exact.covers_profiles(profiles, weights, widths, root_width, deadline):
                return False
        else:
            from .separation import verify

            if not verify(problem, weights, evidence["rup"], deadline=deadline, max_clauses=caps["max_clauses"],
                          max_proof_literals=caps["max_proof_literals"]):
                return False
        if (json.dumps(receipt["inequality"], sort_keys=True)
                != json.dumps(_inequality(problem, weights), sort_keys=True)):
            return False
        masses = distribution(case, receipt["target"])
        if receipt["target"] != list(map(str, masses)):
            return False
        price = term_evaluator(case, masses)
        costs = _costs(problem, price, deadline)
        lhs = price(problem.root.term)
        rhs = _objective(weights, costs)
        if any(receipt[key] != str(value) for key, value in (("lhs", lhs), ("rhs", rhs), ("gap", lhs - rhs))):
            return False
        optimality = evidence["optimality"]
        if optimality is None:
            return not receipt["optimal"]
        return receipt["optimal"] and _verify_prices(problem, optimality, costs, rhs, widths, root_width, caps, deadline)
    except (_Limit, ProblemLimit, TypeError, ValueError, KeyError, IndexError, OverflowError,
            RecursionError, MemoryError):
        return False
