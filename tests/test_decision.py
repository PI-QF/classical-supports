"""Regression checks for finite grids, partial queries and district refutations."""

import copy
from itertools import combinations
from pathlib import Path
import unittest

from classical_supports.decision import decide, verify_decision
from classical_supports.model import Case


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def example(name):
    return Case.from_json((EXAMPLES / (name + ".json")).read_text())


class DecisionTests(unittest.TestCase):
    def test_three_strategies_two_domains(self):
        for mode in ("fraser", "district"):
            for strategy in ("lazy", "eager", "blockers"):
                for name, expected in (("triangle-w", "incompatible"),
                                       ("district-reentry", "compatible")):
                    with self.subTest(mode=mode, strategy=strategy, name=name):
                        case = example(name)
                        cert = decide(case, mode=mode, strategy=strategy)
                        self.assertEqual(cert["status"], expected)
                        self.assertTrue(verify_decision(case, cert))

    def test_projection_then_private_source(self):
        case = example("district-reentry")
        ordinary = decide(case, mode="fraser")
        compressed = decide(case)
        self.assertEqual(ordinary["stats"]["worlds"], 49)
        self.assertEqual(compressed["stats"]["worlds"], 14)
        self.assertEqual(sorted(compressed["source_cards"]), [2, 7])

    def test_partial_anchors_do_not_establish_complete_compatibility(self):
        case = example("triangle-w")
        for pair in combinations(case.events, 2):
            cert = decide(case, required=pair, mode="fraser")
            self.assertEqual(cert["status"], "requirements-satisfied")
            self.assertEqual(cert["source_cards"], [2, 2, 2])
            self.assertTrue(verify_decision(case, cert))
            self.assertFalse(verify_decision(case, dict(cert, status="compatible")))
            self.assertFalse(verify_decision(case, dict(cert, required=[])))
        empty = decide(case, required=[])
        self.assertEqual(empty["status"], "requirements-satisfied")
        self.assertTrue(verify_decision(case, empty))
        for invalid in ([[True, 0, 0]], [[1, 1, 1]]):
            with self.assertRaises(ValueError):
                decide(case, required=invalid)

    def test_partial_exclusion_and_minimal_indexed_core(self):
        # Independent supports require their Cartesian closure. Two diagonal
        # anchors already force the missing cross event; a third is superfluous.
        data = example("independent-bits").to_dict()
        data["support"]["events"].append(["0", "1"])
        case = Case.from_dict(data)
        cert = decide(case, mode="fraser", required=((0, 0), (1, 1)),
                      strategy="eager", minimize_cuts=True)
        self.assertEqual(cert["status"], "incompatible")
        self.assertTrue(verify_decision(case, cert))
        self.assertEqual(len(cert["cuts"]), 1)
        self.assertFalse(verify_decision(case, dict(cert, cuts=[])))

    def test_fiber_certificate_is_separate_from_indexed_cut_evidence(self):
        case = example("independent-bits")
        cert = decide(case, strategy="blockers", max_worlds=0)
        self.assertEqual(cert["basis"], "district-fibers")
        self.assertNotIn("cuts", cert)
        self.assertTrue(verify_decision(case, cert, max_worlds=0))
        self.assertFalse(verify_decision(case, dict(cert, cuts=[])))
        stripped = copy.deepcopy(cert)
        del stripped["basis"]
        self.assertFalse(verify_decision(case, stripped))
        self.assertFalse(verify_decision(case, cert, max_fiber_clauses=0))
        self.assertEqual(decide(case, strategy="blockers", max_cuts=0)["status"], "unknown")

    def test_proof_reconstruction_by_splitting(self):
        from classical_supports._decision_grid import Grid
        from classical_supports.decision import _split_proof

        case = example("triangle-w")
        cert = decide(case, mode="fraser")
        grid = Grid(case, "fraser")
        proof = _split_proof(grid, cert["cuts"], None, 10_000_000)
        self.assertTrue(verify_decision(case, dict(cert, proof=proof)))

    def test_limits_and_untrusted_evidence(self):
        case = example("triangle-w")
        for kwargs in ({"max_worlds": 1}, {"max_entries": 1}, {"max_cuts": 0},
                       {"timeout": 0}, {"max_iterations": 0}, {"max_proof_literals": 0}):
            result = decide(case, **kwargs)
            self.assertEqual(result["status"], "unknown")
            self.assertFalse(verify_decision(case, result))
        cert = decide(case)
        self.assertFalse(verify_decision(case, cert, max_proof_literals=0))
        self.assertFalse(verify_decision(case, cert, max_entries=0))
        self.assertFalse(verify_decision(case, dict(cert, proof=[[False], []])))
        self.assertFalse(verify_decision(case, dict(cert, anchors=[[True]])))
