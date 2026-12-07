"""Exercise the public goals, proof routing and finite search limits together."""

from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

import pytest

from classical_supports import Case, discover_witness, noise_crossing, noisy_support, verify
from classical_supports.cli import main

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture(scope="module")
def w():
    return Case.from_json((EXAMPLES / "triangle-w.json").read_bytes())


@pytest.mark.parametrize("mode,probe,polynomial", [
    ("single", "113/1000", ["1/27", "-23/72", "-5/144", "1/216"]),
    ("pooled", "199/1000", ["1/27", "-7/36", "25/576", "1/216"]),
])
def test_fit_relaxed_roots_against_the_two_w_benchmarks(w, mode, probe, polynomial):
    cert = discover_witness(w, goal="target_gap", placements=mode, target=noisy_support(w, probe),
                            max_roots=1, max_layouts=1)
    assert verify(w, cert)
    assert cert["method"] == "fractional" and cert["optimal"]
    assert noise_crossing(w, cert["inequality"])["polynomial"] == polynomial
    assert cert["search"]["fits_tried"] == 1


def test_noise_ranks_first_loss_even_for_a_nonviolating_probe(w, tmp_path, capsys):
    casefile = str(EXAMPLES / "triangle-w.json")
    path = tmp_path / "fractional.json"
    assert main(["witness", casefile, "--goal", "white_noise", "--noise-levels", "1/2",
                 "--max-roots", "1", "--max-layouts", "1", "-o", str(path)]) == 0
    cert = json.loads(path.read_text())
    assert verify(w, cert) and Fraction(cert["gap"]) < 0
    assert cert["fit_noise"] == "1/2"
    assert cert["threshold"]["polynomial"] == ["1/27", "-7/36", "25/576", "1/216"]
    assert main(["explain", casefile, str(path)]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["antecedent"]["placements_counted"] == 8
    assert report["conclusions"] and all("weight" in r and r["event"] for r in report["conclusions"])
    forged = deepcopy(cert)
    forged["threshold"]["interval"] = ["1", "1"]
    assert not verify(w, forged)
    assert not verify(w, dict(cert, goal="target_gap"))
    assert not verify(w, dict(cert, fit_noise="1/8"))
    assert not verify(w, cert, time_limit=0)


def test_restrict_antecedent_and_keep_it_intact():
    case = Case.from_json((EXAMPLES / "independent-bits.json").read_bytes())
    cert = discover_witness(case, anchors=case.events, relax=False)
    assert verify(case, cert)
    factors = cert["inequality"]["lhs"][0][1]
    assert [tuple(a for _, a in f) for f in factors] == list(case.events)
    assert discover_witness(case, anchors=[case.events[0]], relax=False)["status"] == "unknown"
    assert discover_witness(case, anchors=case.events, max_anchors=1)["status"] == "unknown"


def test_goals_and_budgets_are_explicit(w):
    for opts in (dict(goal="target_gap"), dict(goal="white_noise", target=noisy_support(w, 0)),
                 dict(placements="pooled"), dict(relax=1), dict(goal="white_noise", noise_levels="1/2"),
                 dict(anchors=[[True, 0, 0]])):
        with pytest.raises(ValueError):
            discover_witness(w, **opts)
    capped = discover_witness(w, goal="white_noise", time_limit=0)
    assert capped["status"] == "unknown" and "time_limit" in capped["search"]["limits_reached"]
    assert not verify(w, capped)
