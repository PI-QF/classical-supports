"""Exact replay of fractional covers on binary and mixed finite response tables."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

import pytest

from classical_supports._orbit_tables import TableOrbits
from classical_supports.model import Case
from classical_supports.orbits import _config, discover_orbit_cover, verify_orbit_cover
from classical_supports.probability import evaluate_inequality, noisy_support

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _case(nodes, support):
    return Case.from_dict({
        "version": 1,
        "graph": {"observed": [{"id": name, "outcomes": list(map(str, range(card))), "parents": list(parents)}
                               for name, card, parents in nodes], "sources": []},
        "support": {"order": [name for name, _, _ in nodes], "events": [list(event) for event in support]},
    })


def _w():
    return Case.from_json((EXAMPLES / "triangle-w.json").read_text())


def _physical_w():
    # Rational parameters for the two-qubit near-W experiment at visibility
    # 1249/2000. Use the Born expectations to obtain eight exact masses.
    zero, skip, t, first, second = map(F, (
        "0.629219092738504452532789517022404258025002315590304748171005808794246",
        "0.132336500215165378383703873342128283289114352284118696556959756193615",
        "0.545944023692895667506992412539357622035749608812857512628354210289576",
        "3.374493868813989490469053386063855755022635044762610803259180118911464",
        "0.636735037879418381744132131598477291406931118846847442603677411054117",
    ))
    z, x = zip(*(((1-h*h)/(1+h*h), 2*h/(1+h*h)) for h in (first, second)), strict=True)
    local, cross = (1-t*t)/(1+t*t), -2*t/(1+t*t)
    mass = dict.fromkeys(product(range(2), repeat=3), F(0))
    coin = (zero, 1-zero)
    for alpha, beta in product(range(2), repeat=2):
        c = int(alpha == beta == 0)
        pair_weight = coin[alpha] * coin[beta]
        mass[beta, alpha, c] += pair_weight * skip
        for a, b in product(range(2), repeat=2):
            sa, sb = 2*a - 1, 2*b - 1
            expectation = z[beta] * z[alpha] + cross * x[beta] * x[alpha]
            born = (1 + sa * z[beta] * local + sb * z[alpha] * local + sa * sb * expectation) / 4
            mass[a, b, c] += pair_weight * (1 - skip) * born
    return list(mass.values())


def test_exhaustive_table_evaluation_follows_realized_parent():
    case = _case((("B", 3, "A"), ("A", 2, "")), ("00", "21"))
    orbits = TableOrbits(case, _config(1, False, {}), None)
    # At this response table, B(0)=0, B(1)=2, and A emits 1.
    table = (0 * 3 + 2) * 2 + 1
    index = orbits.representatives.index(table)
    site = (0, (0, 0))
    assert orbits.cylinder_counts(((site, 2),))[index] == 1
    assert orbits.cylinder_counts(((site, 0),))[index] == 0


def test_explicit_limits_do_not_claim_a_result():
    case = _w()
    for options in ({"max_tables": 100}, {"max_sites": 11}, {"max_candidates": 10},
                    {"max_symmetries": 8}, {"max_matrix_entries": 10}, {"time_limit": 0}):
        result = discover_orbit_cover(case, **options)
        assert result["status"] == "unknown" and result["reason"]
        assert not verify_orbit_cover(case, result)


@pytest.fixture(scope="module")
def noisy_certificate():
    pytest.importorskip("scipy")
    case = _w()
    return case, discover_orbit_cover(case, noise="199/1000")


def test_recovers_w_threshold_and_exact_dual(noisy_certificate, tmp_path):
    case, cert = noisy_certificate
    assert cert["status"] == "certified" and cert["optimal"] is True
    assert cert["gap"] == "391481/20000000000"
    assert cert["counts"] == {"tables": 4096, "table_orbits": 144, "permutations": 48, "candidates": 95}
    assert len(cert["terms"]) == 6
    assert verify_orbit_cover(case, cert)
    assert max(len(factors) for side in cert["inequality"].values() for _, factors in side) == 3
    for noise in (F(0), F(1, 10), F(199554, 10**6), F(199555, 10**6), F(1)):
        _, _, gap = evaluate_inequality(case, cert["inequality"], noisy_support(case, noise))
        expected = (8 * noise**3 + 75 * noise**2 - 336 * noise + 64) / 8640
        assert gap == expected
        if noise == F(199554, 10**6):
            assert gap > 0
        if noise == F(199555, 10**6):
            assert gap < 0

    path = tmp_path / "receipt.json"
    path.write_text(json.dumps(cert))
    subprocess.run(
        [sys.executable, "-S", "-c",
         "import json,sys; from classical_supports import Case,verify_orbit_cover; "
         "case=Case.from_json(open(sys.argv[1]).read()); "
         "assert verify_orbit_cover(case,json.load(open(sys.argv[2])))",
         str(EXAMPLES / "triangle-w.json"), str(path)],
        cwd=EXAMPLES.parent, check=True,
    )


@pytest.mark.parametrize("mutation", (
    "weight", "indexed cylinder", "blocks", "factor", "target", "dual", "inequality", "scope", "matching distribution",
))
def test_refuses_changed_evidence(noisy_certificate, mutation):
    case, original = noisy_certificate
    cert = deepcopy(original)
    if mutation == "weight":
        cert["terms"][0]["weight"] = "7"
    elif mutation == "indexed cylinder":
        cert["terms"][0]["event"][0][1][0] = 3
    elif mutation == "blocks":
        cert["terms"][0]["blocks"].pop()
    elif mutation == "factor":
        cert["terms"][0]["factors"][0][0][1] ^= 1
    elif mutation == "target":
        cert["target"] = ["1/8"] * 8
    elif mutation == "dual":
        cert["dual"]["prices"].clear()
    elif mutation == "inequality":
        cert["inequality"]["lhs"][0][0] = "1"
    elif mutation == "scope":
        cert["scope"]["order"] = 1
    else:
        cert["dual"]["matching_distribution"] = True
    assert not verify_orbit_cover(case, cert)


def test_mixed_observed_arrow_cases():
    pytest.importorskip("scipy")
    impossible = _case((("A", 3, ""), ("B", 2, ""), ("C", 2, "A")), ("000", "111", "201"))
    witness = discover_orbit_cover(impossible)
    assert witness["status"] == "certified" and witness["optimal"]
    assert witness["gap"] == "10/81" and verify_orbit_cover(impossible, witness)
    feasible = _case((("A", 2, ""), ("B", 3, "A")), ("00", "12"))
    bound = discover_orbit_cover(feasible)
    assert bound["status"] == "no_violation" and bound["optimal"]
    assert verify_orbit_cover(feasible, bound)
    assert not verify_orbit_cover(impossible, bound)


def test_quantum_target_has_zero_optimum(noisy_certificate):
    case, witness = noisy_certificate
    target = _physical_w()
    reference = noisy_support(case, "751/2000")
    assert sum(abs(a-b) for a,b in zip(target, reference, strict=True)) < F(6, 10**70)
    assert evaluate_inequality(case, witness["inequality"], target)[2] < 0
    result = discover_orbit_cover(case, target=target, party_symmetry=False)
    assert result["status"] == "no_violation" and result["optimal"]
    assert result["dual"]["matching_distribution"]
    assert result["dual"]["matching_scope"] == "averaged_observable_rows"
    assert result["counts"]["candidates"] == 385
    assert verify_orbit_cover(case, result)


def test_replay_has_its_own_caps(noisy_certificate):
    case, cert = noisy_certificate
    assert not verify_orbit_cover(case, cert, time_limit=0)
    assert not verify_orbit_cover(case, cert, limits={"max_tables": 4000})


def test_party_averaging_limits_the_matching_claim():
    pytest.importorskip("scipy")
    case = _case(tuple((node, 2, "") for node in "ABC"), tuple(product("01", repeat=3)))
    target = [F(value, 16) for value in (2, 3, 1, 2, 2, 1, 3, 2)]
    averaged = discover_orbit_cover(case, order=1, target=target)
    full = discover_orbit_cover(case, order=1, target=target, party_symmetry=False)
    assert averaged["dual"]["matching_distribution"] and verify_orbit_cover(case, averaged)
    assert not full["dual"]["matching_distribution"] and verify_orbit_cover(case, full)
