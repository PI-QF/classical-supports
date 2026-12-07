"""Negative controls for certificate replay, including the integer proof kernel."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
from pathlib import Path
import random
import unittest

from classical_supports._cover_ir import Layout
from classical_supports._cover_search import conflict
from classical_supports._decision_rup import RupChecker
from classical_supports.covers import discover_cover, verify_cover
from classical_supports.probability import evaluate_inequality
from classical_supports.decision import decide, verify_decision
from classical_supports.model import Case


def case(events):
    return Case.from_dict({
        "version": 1,
        "graph": {
            "observed": [
                {"id": x, "outcomes": ["off", "on"], "parents": []}
                for x in ("A", "B")
            ],
            "sources": [],
        },
        "support": {"order": ["A", "B"], "events": [list(row) for row in events]},
    })


def unit_conflict(formula, clause):
    """Reference BCP from scratch on the negation of a claimed RUP lemma."""
    rows = [set(row) for row in formula if not any(-lit in row for lit in row)]
    rows.extend({-lit} for lit in clause)
    while True:
        if any(not row for row in rows):
            return True
        unit = next((next(iter(row)) for row in rows if len(row) == 1), None)
        if unit is None:
            return False
        rows = [row - {-unit} for row in rows if unit not in row]


class AdversarialDecisionTests(unittest.TestCase):
    def test_model_table_and_anchor_tampering(self):
        target = case([("off", "off"), ("on", "off")])
        certificate = decide(target)
        self.assertTrue(verify_decision(target, certificate))
        for field, replacement in [
            ("tables", [[0, 0], [0]]),    # Loses the positive A=on record.
            ("tables", [[False, 1], [0]]),  # JSON Booleans are not outcome indices.
            ("tables", [[0, 2], [0]]),   # Valid Python integer, outside alphabet.
            ("source_cards", []),
            ("anchors", []),
        ]:
            forged = deepcopy(certificate)
            forged[field] = replacement
            with self.subTest(field=field, replacement=replacement):
                self.assertFalse(verify_decision(target, forged))

    def test_invalid_unsat_proofs_or_premises(self):
        target = case([("off", "off"), ("on", "on")])
        # Use the full-grid baseline even if district mode has a shorter blocker.
        certificate = decide(target, mode="fraser")
        self.assertEqual(certificate["status"], "incompatible")
        self.assertTrue(verify_decision(target, certificate))
        other = case([("off", "on"), ("on", "off")])
        self.assertFalse(verify_decision(other, certificate))
        self.assertFalse(verify_decision(target, dict(certificate, status="unknown")))
        self.assertFalse(verify_decision(target, dict(certificate, proof=[])))
        self.assertFalse(verify_decision(target, dict(certificate, cuts=[])))
        for bogus in ([False, 0], [2, 0], [-1, 0]):
            forged = deepcopy(certificate)
            forged["cuts"][0][0] = bogus
            self.assertFalse(verify_decision(target, forged))
        forged = deepcopy(certificate)
        forged["cuts"][0][1] = list(target.events[0])
        self.assertFalse(verify_decision(target, forged))


    def test_district_blocker_receipt_rejects_forged_basis_or_proof(self):
        target = Case.from_json((Path(__file__).parents[1] / "examples" / "instrumental.json").read_bytes())
        receipt = decide(target, strategy="blockers")
        self.assertEqual(receipt["status"], "incompatible")
        self.assertTrue(verify_decision(target, receipt))
        for changes in ({"basis": "indexed-worlds"}, {"cuts": []}, {"proof": []},
                        {"strategy": "eager"}, {"source_cards": [1, 1]}):
            with self.subTest(changes=changes):
                self.assertFalse(verify_decision(target, dict(receipt, **changes)))

    def test_blocker_model_checks_forbidden_fibers(self):
        # The re-entry support allows every outcome except 111. Change only
        # off-anchor response entries so anchors persist but a mixed world
        # produces 111. Fiber replay must detect it independently of SAT.
        target = Case.from_json((Path(__file__).parents[1] / "examples" / "district-reentry.json").read_bytes())
        receipt = decide(target, strategy="blockers")
        self.assertTrue(verify_decision(target, receipt))
        from classical_supports._decision_grid import Grid
        grid = Grid(target, "district")
        touched = [{grid.slot(i, w, e) for w, e in zip(grid.anchors, target.events)}
                   for i in range(len(target.cards))]
        for trial in range(1, 17):
            forged = deepcopy(receipt)
            rng = random.Random(trial)
            for i, table in enumerate(forged["tables"]):
                for j in range(len(table)):
                    if j not in touched[i]:
                        table[j] = rng.randrange(target.cards[i])
            if any(grid.evaluate(forged["tables"], w) not in target.events for w in grid.worlds()):
                self.assertFalse(verify_decision(target, forged))
                break
        else:
            self.fail("the negative control did not produce a forbidden outcome")

    def test_rup_against_fresh_unit_propagation(self):
        # Probe every non-tautological lemma on four variables. Reusing the
        # checker across probes also exercises watch movement on rollback.
        rng = random.Random(80419)
        probes = [
            tuple(sign * i for i, sign in enumerate(signs, start=1) if sign)
            for signs in product((-1, 0, 1), repeat=4)
        ]
        for _ in range(12):
            formula = [rng.choice(probes[1:-1]) for _ in range(8)]
            checker = RupChecker(4)
            for row in formula:
                checker.add(row)
            for row in probes:
                self.assertEqual(checker.accepts(row), unit_conflict(formula, row),
                                 (formula, row))

    def test_unsat_formula_can_require_a_nonempty_proof(self):
        formula = [(1, 2), (1, -2), (-1, 2), (-1, -2)]
        checker = RupChecker(2)
        for row in formula:
            checker.add(row)
        self.assertFalse(checker.accepts(()))
        self.assertTrue(checker.accepts((1,)))
        checker.add((1,))
        self.assertTrue(checker.accepts(()))


class DirectedCoverTests(unittest.TestCase):
    def test_equal_direct_input_does_not_fix_an_unobserved_parent(self):
        data = case([("off", "off"), ("on", "on")]).to_dict()
        data["graph"]["observed"][1]["parents"] = ["A"]
        graph = Case.from_dict(data)
        layout = Layout(graph)
        # B uses the same direct latent draw in both worlds. Its other
        # argument is the evaluated A, which depends on a different draw.
        left, right = (0, 0), (1, 0)
        child = {layout.site(1, left): 0, layout.site(1, right): 1}
        self.assertIsNone(conflict(layout, child))
        parent = layout.site(0, left), layout.site(0, right)
        self.assertIsNone(conflict(layout, {**child, parent[0]: 0, parent[1]: 1}))
        self.assertIsNotNone(conflict(layout, {**child, parent[0]: 0, parent[1]: 0}))

    def test_discovered_instrumental_cover_on_independent_model_oracle(self):
        target = Case.from_json((Path(__file__).parents[1] / "examples" / "instrumental.json").read_bytes())
        certificate = discover_cover(target)
        self.assertTrue(verify_cover(target, certificate))
        # X(V), A(X,U), B(A,U) with two independent fair roots. Enumerate all
        # 4 × 16 × 16 response tables without using the discovery grid.
        laws = set()
        local = list(product(range(2), repeat=4))
        for xmap, amap, bmap in product(product(range(2), repeat=2), local, local):
            counts = [0] * 8
            for u, v in product(range(2), repeat=2):
                x = xmap[v]
                a = amap[2 * x + u]
                b = bmap[2 * a + u]
                counts[4 * x + 2 * a + b] += 1
            laws.add(tuple(counts))
        for counts in laws:
            law = [Fraction(n, 4) for n in counts]
            left, right, _ = evaluate_inequality(target, certificate["inequality"], law)
            self.assertLessEqual(left, right, counts)
