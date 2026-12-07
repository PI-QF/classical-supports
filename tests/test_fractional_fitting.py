"""Exact weighted cover fit and replay across enumeration and SAT."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from classical_supports.decision import _Limit
from classical_supports.model import Case
from classical_supports.probability import noisy_support
from classical_supports.witness.fitting import fit_cover, verify_fractional
from classical_supports.witness.problem import build_problem


def wrap(case, result):
    return {"format": "classical-supports/witness-v1", "goal": "target", "status": "witness",
            "method": "fractional", "fingerprint": case.fingerprint, **result}


@pytest.fixture(scope="module")
def w():
    case = Case.from_graph(
        ("A", "B", "C"), sources={"X": ("A", "B"), "Y": ("B", "C"), "Z": ("C", "A")},
        events=((1, 0, 0), (0, 1, 0), (0, 0, 1)),
    )
    root = (((0, (1, 0)), 1), ((1, (0, 1)), 1), ((2, (0, 1)), 1))
    full = tuple((node, letters) for node in range(3) for letters in product(range(2), repeat=2))
    compact = tuple((node, (0, 0)) for node in range(3)) + tuple(site for site, _ in root)
    return case, root, compact, full


@pytest.fixture(scope="module")
def spiral(w):
    pytest.importorskip("scipy")
    case, root, sites, _ = w
    problem = build_problem(case, root, sites, "single")
    target = noisy_support(case, "1/10")
    return case, problem, target, wrap(case, fit_cover(problem, target, backend="enumerate"))


def test_spiral_target_exact_replay(spiral):
    case, _, _, cert = spiral
    assert (cert["lhs"], cert["rhs"], cert["gap"]) == ("343/8000", "31/800", "33/8000")
    assert cert["optimal"] is True
    assert cert["evidence"]["optimality"]["prices"]
    assert verify_fractional(case, cert)
    assert not verify_fractional(case, cert, deadline=0)


def test_sat_constraint_generation_and_dependency_free_replay(spiral, tmp_path):
    case, problem, target, reference = spiral
    cert = wrap(case, fit_cover(problem, target, backend="sat"))
    assert cert["optimal"] and cert["rhs"] == reference["rhs"]
    assert cert["evidence"]["rup"][-1] == []
    assert verify_fractional(case, cert)
    certificate = tmp_path / "proof.json"
    scenario = tmp_path / "case.json"
    certificate.write_text(json.dumps(cert))
    scenario.write_text(json.dumps(case.to_dict()))
    root_dir = Path(__file__).resolve().parents[1]
    subprocess.run(
        [sys.executable, "-S", "-c",
         "import json,sys; from classical_supports.model import Case; "
         "from classical_supports.witness.fitting import verify_fractional; "
         "assert verify_fractional(Case.from_json(open(sys.argv[1]).read()),json.load(open(sys.argv[2])))",
         str(scenario), str(certificate)],
        cwd=root_dir, env=dict(os.environ, PYTHONPATH=str(root_dir)), check=True,
    )
    cert["evidence"]["rup"].pop()
    assert not verify_fractional(case, cert)


@pytest.mark.parametrize("mutation", ("pool", "weights", "duals", "inequality", "target", "optimal"))
def test_replay_rejects_mutations(spiral, mutation):
    case, _, _, good = spiral
    cert = deepcopy(good)
    evidence = cert["evidence"]
    if mutation == "pool":
        evidence["pool_sha256"] = "0" * 64
    elif mutation == "weights":
        evidence["weights"].clear()
    elif mutation == "duals":
        evidence["optimality"]["prices"][0][1] = "100"
    elif mutation == "inequality":
        cert["inequality"]["lhs"][0][1][0][0][0] = False
    elif mutation == "target":
        cert["target"] = ["1/8"] * 8
    else:
        cert["optimal"] = False
    assert not verify_fractional(case, cert)


@pytest.mark.parametrize("mode,points,formula", (
    ("single", (1145378, 1145379), lambda e: (2 * e**3 - 15 * e**2 - 138 * e + 16) / 432),
    ("pooled", (1995542, 1995543), lambda e: (8 * e**3 + 75 * e**2 - 336 * e + 64) / 1728),
))
def test_w_threshold_brackets_with_exact_finite_pool_duals(w, mode, points, formula):
    pytest.importorskip("scipy")
    case, root, _, sites = w
    problem = build_problem(case, root, sites, mode)
    if mode == "pooled":
        assert len(problem.root.images) == 8
        assert len({len(row.images) for row in problem.rows}) > 1
    for i, point in enumerate(points):
        noise = F(point, 10**7)
        cert = wrap(case, fit_cover(problem, noisy_support(case, noise), backend="enumerate"))
        assert cert["optimal"] and verify_fractional(case, cert)
        assert F(cert["gap"]) == formula(noise)
        assert (F(cert["gap"]) > 0) == (i == 0)


def test_pooled_primal_checked_against_all_complete_assignments(w):
    pytest.importorskip("scipy")
    case, root, _, sites = w
    problem = build_problem(case, root, sites, "pooled")
    candidate = fit_cover(problem, noisy_support(case, F(199, 1000)), backend="enumerate")
    chosen = [(problem.rows[j], F(weight)) for j, weight in candidate["evidence"]["weights"]]
    for values in problem.cells():
        rhs = sum(weight * F(problem.counts(row, values), len(row.images)) for row, weight in chosen)
        assert F(problem.counts(problem.root, values), len(problem.root.images)) <= rhs


def test_limits_keep_only_checked_incumbents(w):
    case, root, sites, _ = w
    problem = build_problem(case, root, sites, "single")
    target = noisy_support(case, "1/10")
    with pytest.raises(_Limit):
        fit_cover(problem, target, backend="enumerate", limits={"max_assignments": 0})
    with pytest.raises(_Limit):
        fit_cover(problem, target, backend="enumerate", limits={"max_incidence_work": 1})
    with pytest.raises(_Limit):
        fit_cover(problem, target, deadline=0)
    fallback = wrap(case, fit_cover(problem, target, backend="sat", limits={"max_iterations": 0}))
    assert F(fallback["gap"]) <= 0  # The fixed target API retains nonviolating candidates.
    assert not fallback["optimal"]
    assert verify_fractional(case, fallback)
