"""Exact white-noise substitution, root isolation, and witness ranking."""
from fractions import Fraction as Q
from itertools import product
import json
import sys

import pytest

from classical_supports.model import Case
from classical_supports.probability import evaluate_inequality, noisy_support, rational
from classical_supports.witness.noise import compare_crossings, noise_crossing, verify_noise_crossing


def _case(cards, support):
    names = [str(v) for v in range(len(cards))]
    return Case.from_dict({
        "version": 2, "graph": {"observed": [{"id": name, "parents": []} for name in names], "sources": []},
        "support": {"order": names, "cardinalities": list(cards), "events": list(map(list, support))},
    })


def _unary(coefficients, *, bits=48):
    # P(X=0) = t/2. This gives any specified univariate margin on the mixture.
    inequality = {"lhs": [], "rhs": []}
    for k, value in enumerate(coefficients):
        if value:
            term = [str(abs(value) * 2**k), [[[0, 0]]] * k]
            inequality["lhs" if value > 0 else "rhs"].append(term)
    case = _case((2,), [(1,)])
    report = noise_crossing(case, inequality, bits=bits)
    assert verify_noise_crossing(case, inequality, json.loads(json.dumps(report)))
    return report


@pytest.mark.parametrize("coefs,status,point", [
    ([0], "not-violated-at-zero", "0"),
    ([-1, 9], "not-violated-at-zero", "0"),
    ([0, 1], "not-violated-at-zero", "0"),
    ([5], "positive-through-one", None),
    ([1, -1], "first-loss", "1"),
    ([1, -4, 4], "first-loss", "1/2"),               # even multiplicity, same sign after
    ([3, -16, 16], "first-loss", "1/4"),             # loss then re-entry at 3/4
    ([1, -3, 2], "first-loss", "1/2"),               # end root cannot mask earlier one
])
def test_endpoints_tangencies_and_reentry(coefs, status, point):
    report = _unary(coefs)
    assert report["status"] == status
    assert report["interval"] == (None if point is None else [point, point])
    assert list(map(Q, report["polynomial"])) == coefs


def test_nondyadic_double_root_is_the_only_root_in_a_coarse_interval():
    # (1-3t)^2 (2-5t). Both roots precede 1/2; the first is a tangent.
    r = _unary([2, -17, 48, -45], bits=0)
    lo, hi = map(Q, r["interval"])
    assert lo < Q(1, 3) <= hi < Q(2, 5)
    # Exact ranking also resolves ties between distinct polynomials.
    assert compare_crossings(r, _unary([1, -3])) == 0


def test_compare_nearby_margins_and_an_irrational_shared_root():
    # t = 1/sqrt(2) is shared by (1-2t^2) and (1-2t^2)(1+t).
    r = _unary([1, 0, -2])
    equal = _unary([1, 1, -2, -2])
    lo, hi = map(Q, r["interval"])
    assert 2 * lo * lo < 1 < 2 * hi * hi
    assert hi - lo <= Q(1, 2**48)
    assert compare_crossings(r, equal) == 0
    # These distinct irrational roots share their first 80 binary digits.
    later = _unary([1 + Q(1, 2**90), 0, -2], bits=1)
    assert compare_crossings(r, later) == -1
    assert compare_crossings(later, equal) == 1
    assert compare_crossings(_unary([0]), r) == -1
    assert compare_crossings(r, _unary([5])) == -1


def test_marginal_substitution_matches_dense_exact_evaluation_on_mixed_alphabets():
    case = _case((3, 2, 2), [(2, 0, 1), (0, 1, 0), (1, 0, 1)])
    inequality = {
        "lhs": [["5/3", [[[2, 1]], [[0, 2], [1, 0]]]], ["1/7", [[], [[2, 1], [2, 1]]]]],
        "rhs": [["2/9", []], ["8", [[[0, 1], [0, 0]]]]],
    }
    report = noise_crossing(case, inequality)
    for t in [Q(0), Q(1, 7), Q(3, 10), Q(1)]:
        expected = evaluate_inequality(case, inequality, noisy_support(case, t))[2]
        assert sum(Q(c) * t**i for i, c in enumerate(report["polynomial"])) == expected
    assert not verify_noise_crossing(case, inequality, {**report, "polynomial": ["0"]})
    assert not verify_noise_crossing(case, inequality, {**report, "bits": 2**99})


def test_triangle_w_full_union_crossing_agrees_with_dense_replay():
    anchors = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    case = _case((2, 2, 2), anchors)
    factors = {e: [[i, a] for i, a in enumerate(e)] for e in product(range(2), repeat=3)}
    inequality = {"lhs": [["1", [factors[e] for e in anchors]]],
                  "rhs": [["4", [f]] for e, f in factors.items() if e not in anchors]}
    report = noise_crossing(case, inequality)
    assert report["status"] == "first-loss"
    assert Q(report["polynomial"][0]) == Q(1, 27)
    lo, hi = map(Q, report["interval"])
    assert evaluate_inequality(case, inequality, noisy_support(case, lo))[2] >= 0
    assert evaluate_inequality(case, inequality, noisy_support(case, hi))[2] <= 0


def test_decimal_exponent_guard_survives_disabled_interpreter_digit_limit(monkeypatch):
    monkeypatch.setattr(sys, "get_int_max_str_digits", lambda: 0)
    assert rational("5E-004") == Q(1, 2000)
    for exponent in ("+4_301", "-4301", "٤٣٠١", "9" * 10_000):
        with pytest.raises(ValueError, match="exponent"):
            rational("1e" + exponent)
