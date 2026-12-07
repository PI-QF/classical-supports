"""Tests of observational exogenization and its named input validation."""

import unittest

from classical_supports.latent_dag import exogenize
from classical_supports.model import Case


class LatentDagTest(unittest.TestCase):
    def test_projects_hidden_paths_and_stops_at_observations(self):
        case = exogenize(
            ("A", "B", "C", "D", "E"),
            ("U", "H", "Q", "K", "Unused"),
            (
                ("A", "H"), ("U", "H"), ("H", "B"), ("H", "Q"), ("Q", "C"),
                ("Q", "D"), ("H", "D"), ("B", "K"), ("K", "E"), ("C", "E"),
            ),
            order=("E", "D", "C", "B", "A"),
            events=((0, 1, 0, 1, 1),),
            cardinalities=(2, 3, 1, 2, 2),
        )
        self.assertEqual(case.parents, ((), (0,), (0,), (0,), (1, 2)))
        self.assertEqual(case.sources, ("U", "H", "Q", "K", "@private:A"))
        self.assertEqual(case.source_children, ((1, 2, 3), (1, 2, 3), (2, 3), (4,), (0,)))
        self.assertEqual(case.source_parents, ((4,), (0, 1), (0, 1, 2), (0, 1, 2), (3,)))
        self.assertEqual(case.events, ((1, 1, 0, 1, 0),))
        self.assertEqual(case.cards, (2, 2, 1, 3, 2))
        self.assertEqual(case.districts, ((0,), (1, 2, 3), (4,)))
        self.assertEqual(Case.from_dict(case.to_dict()), case)

    def test_pure_observed_dag_uses_private_roots(self):
        observed = ("A", "B")
        arrows = (("B", "A"),)
        events = ((2, 0),)
        self.assertEqual(
            exogenize(observed, (), arrows, events=events),
            Case.from_graph(observed, arrows=arrows, events=events),
        )

    def test_rejects_invalid_dag_before_projecting(self):
        for hidden, arrows, message in (
            (("A",), (), "IDs must be distinct"),
            (("H", "H"), (), "duplicate names"),
            (("H",), (("H", "Missing"),), "unknown node"),
            (("H",), (("H", "A"), ("H", "A")), "repeats the arrow"),
            (("H",), (("A", "H"), ("H", "A")), "directed cycle"),
            (("H", "K"), (("H", "K"), ("K", "H")), "directed cycle"),
        ):
            with self.subTest(hidden=hidden, arrows=arrows):
                with self.assertRaisesRegex(ValueError, message):
                    exogenize(("A",), hidden, arrows, events=((0,),))

    def test_imports_legacy_named_alphabets(self):
        case = exogenize({"A": ("off", "on", "unknown")}, (), (), events=(("on",),))
        self.assertEqual(case.cards, (3,))
        self.assertEqual(case.events, ((1,),))
        self.assertEqual(case.to_dict()["version"], 2)


if __name__ == "__main__":
    unittest.main()
