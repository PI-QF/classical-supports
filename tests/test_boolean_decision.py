from itertools import product
from pathlib import Path
from unittest.mock import PropertyMock, patch

import pytest
from pysat.solvers import NoSuchSolverError

from classical_supports import Case, DecisionInconclusive, decide, is_compatible, verify_decision
from classical_supports._decision_grid import Grid

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def case(name):
    return Case.from_json((EXAMPLES / (name+".json")).read_text())


@pytest.mark.parametrize("mode", ["fraser", "district"])
@pytest.mark.parametrize("strategy", ["lazy", "eager", "blockers"])
def test_boolean_parity_and_no_receipt_work(mode, strategy):
    for name in ("triangle-w", "triangle-w-vacuum", "district-reentry", "instrumental"):
        data = case(name)
        checked = decide(data, mode=mode, strategy=strategy)
        assert verify_decision(data, checked)
        with patch("classical_supports.decision._refutation", side_effect=AssertionError), \
             patch.object(Case, "fingerprint", new_callable=PropertyMock, side_effect=AssertionError):
            assert is_compatible(data, mode=mode, strategy=strategy) is (checked["status"] == "compatible")


def test_boolean_limits_partial_scope_and_native_options():
    data = case("triangle-w")
    assert is_compatible(data, required=data.events[:2], solver_name="mgh",
                         solver_options={"use_timer": True}) is True
    for limits in ({"max_worlds": 0}, {"timeout": 0}, {"max_iterations": 0}, {"max_cuts": 0}):
        with pytest.raises(DecisionInconclusive) as exc:
            is_compatible(data, **limits)
        assert exc.value.reason == decide(data, **limits)["reason"]
    with pytest.raises(NoSuchSolverError):
        is_compatible(data, solver_name="not-a-solver")


def test_eager_boolean_uses_complete_formula_without_decoding():
    with patch.object(Grid, "decode", side_effect=AssertionError):
        assert is_compatible(case("triangle-w-vacuum"), strategy="eager") is True
        assert is_compatible(case("triangle-w-vacuum"), strategy="blockers") is True


def test_sparse_wide_with_two_worlds_and_huge_context_ids():
    names = [f"A{i}" for i in range(65)]
    data = Case.from_dict({"version": 2,
        "graph": {"observed": [{"id": n, "parents": names[:-1] if n == names[-1] else []}
                              for n in names], "sources": [{"id": "common", "children": names}]},
        "support": {"order": names, "events": [[0]*65, [1]*65]}})
    for mode in ("district", "fraser"):
        cert = decide(data, mode=mode)
        assert cert["storage"] == "sparse-qpc-v1"
        assert cert["status"] == "compatible" and verify_decision(data, cert)
        assert len(cert["responses"]) == 65 and cert["responses"][-1][1] == 2**65-1
        assert cert["stats"]["allocated_entries"] == 130
        assert is_compatible(data, mode=mode) is True
        assert decide(data, mode=mode, storage="dense")["status"] == "unknown"
        assert not verify_decision(data, dict(cert, responses=[[64, 2**65, 1]]))
        assert not verify_decision(data, dict(cert, responses=cert["responses"]*2))


@pytest.mark.parametrize("strategy", ["lazy", "eager"])
def test_sparse_refutations_regenerate_first_visit_numbering(strategy):
    data = case("triangle-w")
    r = decide(data, mode="fraser", strategy=strategy, storage="sparse", minimize_cuts=True)
    assert r["status"] == "incompatible" and verify_decision(data, r)
    assert not verify_decision(data, dict(r, cuts=[]))
    # Bounded proof/model parsing must not allocate the theoretical dense array.
    assert not verify_decision(data, r, max_entries=1)


@pytest.mark.parametrize("storage,strategy", [
    ("sparse", "lazy"), ("sparse", "eager"), ("dense", "lazy"), ("dense", "eager"),
    ("dense", "blockers"),
])
def test_full_support_checks_anchors_and_domains_without_scanning(storage, strategy):
    names = tuple("ABCDEF")
    events = tuple(product(range(2), repeat=len(names)))
    data = Case.from_graph(names, events=events)
    with patch.object(Grid, "worlds", side_effect=AssertionError("full support needs no scan")):
        for required in (None, [events[0], events[-1]], []):
            options = dict(mode="fraser", strategy=strategy, storage=storage, required=required,
                           max_worlds=0)
            cert = decide(data, **options)
            assert cert["status"] == ("compatible" if required is None else "requirements-satisfied")
            assert cert["stats"]["scans"] == 0
            assert verify_decision(data, cert, max_worlds=0)
            assert is_compatible(data, **options)
            if required is None:
                assert cert["stats"]["worlds"] == 64**6
                if storage == "sparse":
                    wrong = {"responses": []}
                    illegal = {"responses": [[0, 0, 2]]}
                else:
                    wrong = {"tables": [[0]*64 for _ in names]}
                    illegal = {"tables": [[2]*64 for _ in names]}
                assert not verify_decision(data, cert | wrong, max_worlds=0)
                assert not verify_decision(data, cert | illegal, max_worlds=0)
