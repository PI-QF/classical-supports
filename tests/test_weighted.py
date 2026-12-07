"""Verification and graph-general discovery for weighted full-anchor certificates."""

from copy import deepcopy
from fractions import Fraction
from importlib.util import find_spec
from pathlib import Path
import unittest
from unittest.mock import patch

from classical_supports.model import Case
from classical_supports.probability import evaluate_inequality, named_inequality, noisy_support
from classical_supports.weighted import (
    _Tables, _anchors, _config, _numpy, discover_weighted_cover, verify_weighted_avoidance,
    verify_weighted_cover, weighted_tables,
)


def example(name):
    return Case.from_json((Path(__file__).parents[1] / "examples" / f"{name}.json").read_text())


class WeightedTest(unittest.TestCase):
    def test_dependency_free_named_multicardinality_case(self):
        case = Case.from_graph(
            {"A": ("red", "green", "blue"), "B": ("no", "yes")},
            events=(("red", "no"), ("blue", "yes")),
        )
        with patch("classical_supports.weighted._numpy", return_value=None):
            cert = discover_weighted_cover(case, anchors=((2, 1), (0, 0)))
            self.assertEqual(cert["status"], "witness")
            self.assertEqual(cert["anchors"], [[0, 0], [2, 1]])
            self.assertEqual(cert["rho"], "1/4")
            self.assertFalse(cert["optimal"])
            self.assertTrue(verify_weighted_cover(case, cert))
        self.assertEqual(
            named_inequality(case, cert["inequality"])["lhs"][0]["factors"],
            [{"A": 0, "B": 0}, {"A": 2, "B": 1}],
        )
        self.assertEqual(
            evaluate_inequality(case, cert["inequality"], noisy_support(case, 0)),
            (Fraction(1, 4), Fraction(0), Fraction(1, 4)),
        )

    @unittest.skipIf(find_spec("numpy") is None, "NumPy is optional")
    def test_mixed_radix_vectorization_respects_observed_parents(self):
        case = Case.from_graph(
            {"B": ("a", "b", "c"), "A": ("0", "1"), "X": ("x", "y", "z")},
            arrows=(("X", "A"), ("A", "B")),
            sources={"U": ("A", "B")},
            events=(("a", "0", "x"), ("c", "0", "z")),
        )
        scope = _config({"max_tables": 500, "max_worlds": 20, "max_entries": 30,
                         "max_rows": 100, "max_matrix_entries": 10_000})
        model = _Tables(case, _anchors(case, None), scope, None)
        self.assertGreater(model.table_count, 1)
        for start, batch in model.batches(None, _numpy()):
            self.assertEqual([tuple(row) for row in batch],
                             [model.counts(start + i) for i in range(len(batch))])
        cert = discover_weighted_cover(case)
        self.assertTrue(verify_weighted_cover(case, cert))
        with patch("classical_supports.weighted._numpy", return_value=None):
            self.assertTrue(verify_weighted_cover(case, cert))

    @unittest.skipIf(find_spec("scipy") is None, "SciPy is optional")
    def test_triangle_w_exact_optimum_and_observable_lift(self):
        case = example("triangle-w")
        cert = discover_weighted_cover(case)
        self.assertEqual(cert["status"], "witness")
        self.assertEqual(cert["rho"], "2/57")
        self.assertTrue(cert["optimal"])
        self.assertTrue(verify_weighted_cover(case, cert))
        lhs, rhs, gap = evaluate_inequality(case, cert["inequality"], noisy_support(case, "1/20"))
        self.assertEqual(lhs, Fraction(31, 96) ** 3)
        self.assertEqual(rhs, Fraction(19, 640))
        self.assertGreater(gap, 0)
        rows = named_inequality(case, cert["inequality"])["rhs"]
        self.assertEqual(sum(Fraction(row["coefficient"]) for row in rows), Fraction(19, 4))
        corrupt = deepcopy(cert)
        corrupt["mixture"][0][1] = "1"
        self.assertFalse(verify_weighted_cover(case, corrupt))

    def test_verifier_rejects_modified_certificates(self):
        case = example("independent-bits")
        cert = discover_weighted_cover(case)
        self.assertTrue(verify_weighted_cover(case, cert))
        corruptions = [
            (("version",), True),
            (("rho",), "1"),
            (("anchors", 0, 0), True),
            (("charges", 0, "pattern", 0), False),
            (("charges", 0, "pattern"), [0, 0]),
            (("charges", 0, "event"), [0, 0]),
            (("charges", 0, "weight"), "100/2"),
            (("inequality", "lhs", 0, 1, 0, 0, 0), False),
            (("scope", "max_tables"), 1_048_577),
        ]
        for path, replacement in corruptions:
            with self.subTest(path=path):
                corrupt = deepcopy(cert)
                target = corrupt
                for key in path[:-1]:
                    target = target[key]
                target[path[-1]] = replacement
                self.assertFalse(verify_weighted_cover(case, corrupt))

    def test_exact_replay_rejects_a_plausible_charge_with_no_coverage(self):
        case = Case.from_graph(dict.fromkeys(("A", "B", "C"), ("0", "1")),
                               events=(("0", "0", "0"), ("1", "1", "1")))
        cert = discover_weighted_cover(case)
        self.assertTrue(verify_weighted_cover(case, cert))
        cert["charges"] = [{"pattern": [0, 0, 1], "event": [0, 1, 0], "weight": "1"}]
        cert["rho"] = "1/2"
        cert["optimal"] = False
        cert["mixture"] = []
        cert["inequality"]["rhs"] = [["1", [[[0, 0], [1, 1], [2, 0]]]]]
        # The ledger is self-consistent, but this pattern only gives 001 or
        # 110 when the complete diagonal anchors are satisfied.
        self.assertFalse(verify_weighted_cover(case, cert))

    def test_resource_limits_and_anchor_misses(self):
        w = example("triangle-w")
        limited = discover_weighted_cover(w, max_tables=10)
        self.assertEqual((limited["status"], limited["reason"]), ("unknown", "anchored table limit"))
        self.assertFalse(verify_weighted_cover(w, limited))
        miss = discover_weighted_cover(w, anchors=w.events[:2])
        self.assertEqual(miss["status"], "unknown")
        self.assertIn("avoids all forbidden", miss["reason"])
        timed = discover_weighted_cover(w, time_limit=0)
        self.assertEqual((timed["status"], timed["reason"]), ("unknown", "time limit"))
        with self.assertRaisesRegex(ValueError, "distinct"):
            discover_weighted_cover(w, anchors=(w.events[0],) * 2)

    def test_legacy_receipt_replay(self):
        case = example("independent-bits")
        cert = discover_weighted_cover(case)
        cert["version"] = 1
        cert["case_fingerprint"] = case._legacy_fingerprint()
        del cert["backend"], cert["forbidden"]
        self.assertTrue(verify_weighted_cover(case, cert))

    def test_zero_rows_have_an_exact_avoiding_table(self):
        for case, forbidden in (
            (Case.from_graph(("A",), events=((0,),)), None),
            (Case.from_graph(("A", "B"), sources={"H": ("A", "B")},
                             events=((0, 0), (1, 1))), None),
            (example("independent-bits"), []),
        ):
            for backend in ("enumerate", "sat"):
                with self.subTest(events=case.events, forbidden=forbidden, backend=backend):
                    result = discover_weighted_cover(case, forbidden=forbidden, backend=backend)
                    self.assertEqual(result["status"], "unknown")
                    self.assertTrue(verify_weighted_avoidance(case, result))
                    self.assertEqual(weighted_tables(case, result)[0][1], 1)
                    result["avoiding_table"] = False
                    self.assertFalse(verify_weighted_avoidance(case, result))

    def test_explicit_forbidden_subset_and_sat_proof_limits(self):
        case = example("independent-bits")
        choices = [(0, 1)]
        sat = discover_weighted_cover(case, backend="sat", forbidden=choices)
        enumeration = discover_weighted_cover(case, forbidden=choices)
        self.assertEqual(sat["forbidden"], [[0, 1]])
        self.assertEqual(sat["rho"], enumeration["rho"])
        self.assertTrue(verify_weighted_cover(case, sat))
        self.assertTrue(all(row["event"] == [0, 1] for row in sat["charges"]))
        with self.assertRaisesRegex(ValueError, "outside the support"):
            discover_weighted_cover(case, backend="sat", forbidden=[case.events[0]])
        damaged = deepcopy(sat)
        damaged["rup"].pop()
        self.assertFalse(verify_weighted_cover(case, damaged))
        budget = discover_weighted_cover(case, backend="sat", max_clauses=1)
        self.assertEqual(budget["status"], "unknown")
        self.assertIn("clause limit", budget["reason"])
        near = discover_weighted_cover(example("triangle-w"), backend="sat", forbidden=[(0, 0, 0)])
        self.assertTrue(verify_weighted_avoidance(example("triangle-w"), near))

    def test_sat_challenge_agrees_with_every_small_directed_table(self):
        from pysat.solvers import Glucose4

        from classical_supports._weighted_sat import challenge

        case = example("instrumental")
        scope = _config({"max_tables": 500, "max_worlds": 20, "max_entries": 30,
                         "max_rows": 100, "max_matrix_entries": 10_000})
        model = _Tables(case, case.events, scope, None)
        costs = tuple(1 + j*j for j in range(len(model.rows)))
        charges = tuple(Fraction(cost, sum(costs)) for cost in costs)
        scores = [sum(Fraction(hit, n) * c for hit, n, c in
                      zip(model.counts(i), model.multiplicity, charges, strict=True))
                  for i in range(model.table_count)]
        rho = (min(scores) + max(scores)) / 2
        self.assertLess(min(scores), max(scores))
        clauses, _ = challenge(model, charges, rho, None, 20_000)
        with Glucose4(bootstrap_with=clauses) as solver:
            for i, score in enumerate(scores):
                literals = []
                for node, values in enumerate(model.decode(i)):
                    width = model.grid.widths[node]
                    for slot, value in enumerate(values):
                        first = model.grid.bases[node] + width * slot
                        literals.extend(first + j if value & (1 << j) else -(first + j) for j in range(width))
                self.assertEqual(solver.solve(assumptions=literals), score < rho)

    @unittest.skipIf(find_spec("scipy") is None, "SciPy is optional")
    def test_sat_fallback_keeps_w_optimum_beyond_table_limit(self):
        case = example("triangle-w")
        cert = discover_weighted_cover(case, backend="auto", max_tables=10)
        self.assertEqual(cert["backend"], "sat")
        self.assertEqual(cert["rho"], "2/57")
        self.assertTrue(cert["optimal"])
        self.assertTrue(verify_weighted_cover(case, cert))
        self.assertTrue(weighted_tables(case, cert))


if __name__ == "__main__":
    unittest.main()
