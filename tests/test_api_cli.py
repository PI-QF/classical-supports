"""Exercise the installed interfaces, the receipt dispatcher, and observable lifting."""

from copy import deepcopy
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys

import pytest

from classical_supports import (
    Case, decide, discover_witness, evaluate_inequality,
    noisy_support, verify,
)
from classical_supports.witness.refutation import _inequality
from classical_supports.probability import rational

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def case(name):
    return Case.from_json((EXAMPLES / f"{name}.json").read_bytes())


def cli(command, *args, status=0):
    run = subprocess.run(
        [sys.executable, "-m", "classical_supports", command, *map(str, args)],
        capture_output=True, text=True, check=False,
    )
    assert run.returncode == status, run.stderr
    return json.loads(run.stdout) if run.stdout else run.stderr


def test_indexed_union_counts_distinct_placements():
    # Label patterns with 1, 2 and 3 distinct labels; repeated cut and another
    # representative of the same pattern cannot increase its coefficient.
    anchors = [(i,) for i in range(4)]
    event = (4,)
    worlds = [(0, 0, 0), (0, 0, 1), (1, 1, 3), (1, 0, 2), (1, 0, 2)]
    inequality = _inequality(anchors, [(w, event) for w in worlds])
    occurrences = {tuple(p[i] for i in w) for p in permutations(range(4)) for w in worlds
                   if len(set(w)) > 1}
    assert Fraction(inequality["rhs"][0][0]) == Fraction(len(occurrences), 24) == Fraction(3, 2)
    assert inequality["lhs"] == [["1", [[[0, i]] for i in range(4)]]]


def test_anchor_proofs_and_misapplied_bases():
    target = case("independent-bits")
    anchors = discover_witness(target, from_refutation=True)
    assert verify(target, anchors)
    assert evaluate_inequality(target, anchors["inequality"], noisy_support(target, 0))[2] > 0
    clone = deepcopy(anchors)
    clone["inequality"]["lhs"][0][1][0][0][0] = False
    assert not verify(target, clone)
    assert not verify(case("instrumental"), anchors)
    for mode, strategy in [("district", "lazy"), ("fraser", "blockers")]:
        proof = decide(target, mode=mode, strategy=strategy)
        assert verify(target, proof)
        with pytest.raises(ValueError, match="Fraser-mode"):
            discover_witness(target, refutation=proof)
    with pytest.raises(ValueError, match="indexed"):
        discover_witness(target, from_refutation=True, strategy="blockers")
    for options in [{"max_queries": 1}, {"timeout": 0}]:
        result = discover_witness(target, from_refutation=True, **options)
        assert result["status"] == "unknown" and not verify(target, result)


def test_cli_w_and_file_roundtrip(tmp_path):
    casefile = EXAMPLES / "triangle-w.json"
    path = tmp_path / "witness.json"
    cli("witness", casefile, "--noise", "1/10", "--search", "best", "-o", path)
    assert cli("verify", casefile, path) == {"verified": True, "status": "witness"}
    report = cli("explain", casefile, path)
    assert len(report["conclusions"]) == 4 and "branches" in report["tree"]
    score = cli("evaluate", casefile, path, "--noise", "1/10")
    assert score == {"lhs": "343/8000", "rhs": "31/800", "gap": "33/8000", "violated": True}
    # A dense target supplied by another library takes the same public path.
    targetfile = tmp_path / "law.json"
    targetfile.write_text(json.dumps(list(map(str, noisy_support(case("triangle-w"), "1/10")))))
    assert cli("evaluate", casefile, path, "--target", targetfile) == score
    wrong = json.loads(path.read_text())
    wrong["gap"] = "2"
    path.write_text(json.dumps(wrong))
    assert cli("verify", casefile, path, status=1) == {"verified": False}
    assert cli("witness", casefile, "--max-roots", "0", status=3)["status"] == "unknown"
    assert "noise fraction" in cli("witness", casefile, "--noise", "2", status=2)
    path.write_text('{"version": 1, "version": 2}')
    assert "duplicate JSON key" in cli("verify", casefile, path, status=2)


@pytest.mark.parametrize("opts", [("--from-refutation",), ("--goal", "anchor_guarantee")])
def test_other_cli_witness_methods(tmp_path, opts):
    path = tmp_path / "witness.json"
    casefile = EXAMPLES / "independent-bits.json"
    cli("witness", casefile, *opts, "-o", path)
    assert cli("verify", casefile, path)["verified"]
    assert cli("evaluate", casefile, path, "--noise", "0")["violated"]


def test_exact_numeric_inputs_bound_scientific_expansion():
    assert rational("1.2e-1") == Fraction(3, 25)
    if sys.get_int_max_str_digits():
        with pytest.raises(ValueError):
            rational("1e-1000000000")


def test_weighted_replay_rejects_noncanonical_prices():
    graph = case("independent-bits")
    proof = discover_witness(graph, goal="anchor_guarantee")
    for malformed in ["1e999999999", "1/0", "0/0"]:
        assert not verify(graph, dict(proof, evidence=dict(proof["evidence"], rho=malformed)))


def test_fast_cli_reports_only_conclusive_verdicts_or_unknown():
    path = EXAMPLES / "triangle-w.json"
    assert cli("decide", path, "--fast") == {"status": "incompatible"}
    assert cli("decide", EXAMPLES / "triangle-w-vacuum.json", "--fast") == {"status": "compatible"}
    assert cli("decide", path, "--fast", "--max-iterations", "0", status=3)["status"] == "unknown"
    assert "--fast is incompatible" in cli("decide", path, "--fast", "--minimize-cuts", status=2)


def test_catalogue_full_orbit_and_beyond_dsep():
    graph = EXAMPLES / "independent-bits.json"
    def listing(*options):
        result = cli("catalogue", graph, "--events", "2", *options)
        assert result["status"] == "complete" and not result["unresolved"]
        return [item["events"] for item in result["infeasible"]]
    assert listing("--symmetry", "none") == [[[0, 0], [1, 1]], [[0, 1], [1, 0]]]
    assert listing("--symmetry", "graph") == [[[0, 0], [1, 1]]]
    assert listing("--beyond", "dsep") == []
    assert listing("--beyond", "esep") == []
    result = cli("catalogue", graph, "--events", "2", "--symmetry", "none", "--max-candidates", "1", status=3)
    assert result["status"] == "unknown" and result["reason"]


def test_catalogue_all_sizes_reports_each_exclusion_size():
    graph = EXAMPLES / "independent-bits.json"
    full = cli("catalogue", graph, "--all-sizes")
    assert full["sizes"] == [1, 4] and full["status"] == "complete"
    assert [s["size"] for s in full["infeasible"]] == [2, 3]
    prefix = cli("catalogue", graph, "--up-to", "2")
    assert prefix["infeasible"] == full["infeasible"][:1]
