"""Tests of the named version 1 graph and support representation."""

import json
import re
import unittest

from classical_supports.model import Case


def named_case():
    return {
        "version": 1,
        "graph": {
            "observed": [
                {"id": "B", "outcomes": ["low", "middle", "high"], "parents": ["D", "A"]},
                {"id": "A", "outcomes": ["0", "1"], "parents": []},
                {"id": "C", "outcomes": ["yes"], "parents": ["B"]},
                {"id": "D", "outcomes": ["left", "right"], "parents": []},
            ],
            "sources": [
                {"id": "X", "children": ["C", "A"]},
                {"id": "Y", "children": ["B", "C"]},
            ],
        },
        "support": {
            "order": ["C", "D", "B", "A"],
            "events": [["yes", "right", "high", "0"], ["yes", "left", "middle", "1"]],
        },
    }


class CaseTest(unittest.TestCase):
    def test_indices_follow_graph_declaration(self):
        case = Case.from_dict(named_case())
        self.assertEqual(case.variables, ("B", "A", "C", "D"))
        self.assertEqual(case.alphabets[0], ("low", "middle", "high"))
        self.assertEqual(case.cards, (3, 2, 1, 2))
        self.assertEqual(case.parents, ((1, 3), (), (0,), ()))
        self.assertEqual(case.topological, (1, 3, 0, 2))
        self.assertEqual(case.sources, ("X", "Y", "@private:D"))
        self.assertEqual(case.explicit_source_count, 2)
        self.assertEqual(case.source_parents, ((1,), (0,), (0, 1), (2,)))
        self.assertEqual(case.source_children, ((1, 2), (0, 2), (3,)))
        self.assertEqual(case.districts, ((0, 1, 2), (3,)))
        self.assertEqual(case.events, ((1, 1, 0, 0), (2, 0, 0, 1)))

    def test_canonical_round_trip_and_fingerprint(self):
        case = Case.from_dict(named_case())
        canonical = case.to_dict()
        self.assertEqual(canonical["support"]["order"], ["B", "A", "C", "D"])
        self.assertEqual(canonical["support"]["events"], [
            ["middle", "1", "yes", "left"],
            ["high", "0", "yes", "right"],
        ])
        self.assertEqual([source["id"] for source in canonical["graph"]["sources"]], ["X", "Y"])
        second = Case.from_json(json.dumps(canonical))
        self.assertEqual(second, case)
        self.assertEqual(second.fingerprint, case.fingerprint)
        self.assertRegex(case.fingerprint, r"^[0-9a-f]{64}$")

        canonical["support"]["events"].reverse()
        canonical["graph"]["observed"][0]["parents"].reverse()
        canonical["graph"]["sources"][0]["children"].reverse()
        self.assertEqual(Case.from_dict(canonical).fingerprint, case.fingerprint)
        canonical["support"]["events"].pop()
        self.assertNotEqual(Case.from_dict(canonical).fingerprint, case.fingerprint)

    def test_constructs_from_named_graph_parts(self):
        observed = {
            "B": ("low", "middle", "high"), "A": ("0", "1"),
            "C": ("yes",), "D": ("left", "right"),
        }
        case = Case.from_graph(
            observed,
            arrows=(("D", "B"), ("A", "B"), ("B", "C")),
            sources={"X": ("C", "A"), "Y": ("B", "C")},
            events=(("yes", "right", "high", "0"), ("yes", "left", "middle", "1")),
            order=("C", "D", "B", "A"),
        )
        self.assertEqual(case, Case.from_dict(named_case()))
        with self.assertRaisesRegex(ValueError, "must be a sequence"):
            Case.from_graph({"A": "01"}, events=[("0",)])
        with self.assertRaisesRegex(ValueError, "unknown node"):
            Case.from_graph({"A": ("0",)}, arrows=[("A", "B")], events=[("0",)])

    def test_observed_arrow_does_not_share_a_source(self):
        data = named_case()
        data["graph"]["observed"][0]["parents"] = ["D"]
        data["graph"]["sources"] = [{"id": "@private:D", "children": ["A", "C"]}]
        case = Case.from_dict(data)
        self.assertEqual(case.districts, ((0,), (1, 2), (3,)))
        self.assertEqual(case.sources, ("@private:D", "@private:B", "@private:D:1"))
        self.assertEqual(case.source_parents, ((1,), (0,), (0,), (2,)))
        self.assertEqual(Case.from_dict(case.to_dict()), case)

    def test_rejects_invalid_inputs(self):
        cases = [
            (("version",), True, "integer 1"),
            (("version",), 2, "integer 1"),
            (("graph", "observed"), [], "at least one node"),
            (("graph", "observed", 1, "id"), "B", "duplicate graph id"),
            (("graph", "sources", 1, "id"), "X", "duplicate graph id"),
            (("graph", "sources", 1, "id"), "B", "duplicate graph id"),
            (("graph", "sources", 1, "id"), " ", "nonempty string"),
            (("graph", "sources", 1, "children"), [], "at least one entry"),
            (("graph", "sources", 1, "children"), ["X"], "unknown observed node"),
            (("graph", "sources", 1, "children"), ["B", "B"], "duplicate names"),
            (("graph", "observed", 1, "outcomes"), [], "at least one entry"),
            (("graph", "observed", 1, "outcomes"), ["0", "0"], "duplicate names"),
            (("graph", "observed", 1, "outcomes"), [0, 1], "nonempty string"),
            (("graph", "observed", 1, "parents"), ["A"], "directed cycle"),
            (("graph", "observed", 1, "parents"), ["C"], "directed cycle"),
            (("graph", "observed", 1, "parents"), ["D", "D"], "duplicate names"),
            (("graph", "observed", 1, "parents"), ["X"], "unknown observed node"),
            (("support", "order"), ["A", "B", "C", "X"], "list every observed node"),
            (("support", "order"), ["A", "C"], "list every observed node"),
            (("support", "order"), ["A", "B", "B", "C"], "duplicate names"),
            (("support", "events"), [], "at least one event"),
            (("support", "events", 0), ["yes"], "one outcome per node"),
            (("support", "events", 0, 1), "high", "unknown outcome"),
            (("support", "events", 0, 3), 0, "nonempty string"),
            (("support", "events", 1), ["yes", "right", "high", "0"], "duplicates a support event"),
        ]
        for path, value, message in cases:
            with self.subTest(path=path, value=value):
                data = named_case()
                parent = data
                for key in path[:-1]:
                    parent = parent[key]
                parent[path[-1]] = value
                with self.assertRaisesRegex(ValueError, re.escape(message)):
                    Case.from_dict(data)

    def test_rejects_missing_extra_and_duplicate_object_keys(self):
        data = named_case()
        del data["graph"]["observed"][0]["parents"]
        with self.assertRaisesRegex(ValueError, "missing parents"):
            Case.from_dict(data)
        data = named_case()
        data["graph"]["sources"][0]["parents"] = []
        with self.assertRaisesRegex(ValueError, "unknown fields: parents"):
            Case.from_dict(data)
        with self.assertRaisesRegex(ValueError, "duplicate JSON key 'version'"):
            Case.from_json('{"version":1,"version":1}')


if __name__ == "__main__":
    unittest.main()
