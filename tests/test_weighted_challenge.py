"""Check the integer SAT scoring circuit against exact pinned response tables."""

from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path

import pytest
from pysat.solvers import Glucose4

from classical_supports import Case
from classical_supports.witness._guarantee_sat import challenge
from classical_supports.decision import _Limit
from classical_supports.witness.guarantee import (
    _Tables, _LIMITS, _scoring_scale, fit_guarantee, verify_avoidance,
    verify_guarantee,
)


def make_model(name):
    path = Path(__file__).resolve().parents[1] / "examples" / (name + ".json")
    case = Case.from_json(path.read_text())
    return _Tables(case, case.events[:2], {k: v[0] for k, v in _LIMITS.items()}, None)


def pinned(model, index):
    """Fix all original response bits independently of the comparison gates."""
    out = []
    for v, row in enumerate(model.decode(index)):
        for i, value in enumerate(row):
            for bit in range(model.grid.widths[v]):
                var = model.grid.bases[v] + i*model.grid.widths[v] + bit
                out.append(var if value & (1 << bit) else -var)
    return out


@pytest.mark.parametrize("name", ["triangle-w", "instrumental", "bell-hardy"])
@pytest.mark.parametrize("large_bits", [False, True])
def test_challenger_with_integer_carries_and_strict_ties(name, large_bits):
    model = make_model(name)
    n = len(model.rows)
    # Adjacent odd and even numerators force carries at low and high positions,
    # including positions beyond an int64. Normalization is strictly rational.
    raw = [(2**77 + (1 << (j % 13)) + j if large_bits else j+1) for j in range(n)]
    charges = [F(w, sum(raw)) for w in raw]
    scores = [sum(c*hits/m for c, hits, m in zip(charges, model.counts(i), model.multiplicity))
              for i in range(model.table_count)]
    unit = F(1, 2*sum(raw))
    thresholds = {F(0), F(1), min(scores), max(scores), scores[0]}
    thresholds.update(s + unit for s in (min(scores), scores[model.table_count//2], max(scores)))
    for rho in thresholds:
        clauses, _ = challenge(model, charges, rho, None, 500_000)
        with Glucose4(bootstrap_with=clauses) as solver:
            for i, score in enumerate(scores):
                assert solver.solve(assumptions=pinned(model, i)) == (score < rho)


def test_comparator_stops_when_rational_or_clause_budget_is_exceeded():
    model = make_model("instrumental")
    charges = [F(0)]*len(model.rows)
    charges[0] = F(1, 1 << 512)
    with pytest.raises(_Limit, match="denominator"):
        challenge(model, charges, F(1, 3), None, 100_000)
    charges[0] = F(1, 2)
    with pytest.raises(_Limit, match="clause"):
        challenge(model, charges, F(1, 3), None, 1)


def test_common_denominator_stops_at_first_excess():
    def denominators():
        yield 2**510
        yield 5
        pytest.fail("evaluated more denominators after exceeding the bit limit")

    with pytest.raises(_Limit, match="denominator"):
        _scoring_scale(denominators())


def test_ternary_directed_case_public_sat_and_enumeration_agree():
    case = Case.from_graph(
        ("X", "A", "B"), cardinalities=(2, 2, 3),
        arrows=(("X", "A"), ("A", "B")), sources={"H": ("A", "B")},
        events=((0, 0, 0), (1, 0, 2)),
    )
    sat = fit_guarantee(case, backend="sat")
    enumerated = fit_guarantee(case, backend="enumerate")
    assert sat["status"] == enumerated["status"] == "witness"
    if sat["evidence"]["optimal"] and enumerated["evidence"]["optimal"]:
        assert sat["evidence"]["rho"] == enumerated["evidence"]["rho"] == "1/8"
    assert verify_guarantee(case, sat) and verify_guarantee(case, enumerated)
    assert not verify_guarantee(case, sat | {"fingerprint": "0" * 64})
    assert not verify_guarantee(case, sat | {"evidence": sat["evidence"] | {"rup": []}})
    corrupt = deepcopy(sat)
    corrupt["evidence"]["rup"][-1] = [False]
    assert not verify_guarantee(case, corrupt)
    for backend in ("enumerate", "sat"):
        avoid = fit_guarantee(case, backend=backend, forbidden=[(0, 0, 2)])
        assert verify_avoidance(case, avoid)
