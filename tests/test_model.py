"""Tests of the named graph and numeric support representation."""

from hashlib import sha256
import json
import re
import unittest

from classical_supports.model import Case


def numeric_case():
    return {
        "version": 2,
        "graph": {
            "observed": [
                {"id": "B", "parents": ["D", "A"]},
                {"id": "A", "parents": []},
                {"id": "C", "parents": ["B"]},
                {"id": "D", "parents": []},
            ],
            "sources": [
                {"id": "X", "children": ["C", "A"]},
                {"id": "Y", "children": ["B", "C"]},
            ],
        },
        "support": {
            "order": ["C", "D", "B", "A"],
            "cardinalities": [1, 2, 4, 2],
            "events": [[0, 1, 2, 0], [0, 0, 0, 1]],
        },
    }


def legacy_case(labels):
    return {
        "version": 1,
        "graph": {
            "observed": [{"id": "A", "outcomes": labels, "parents": []}],
            "sources": [],
        },
        "support": {"order": ["A"], "events": [[labels[0]], [labels[2]]]},
    }


def old_hash(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(",", ":")).encode("ascii")).hexdigest()


class CaseTest(unittest.TestCase):
    def test_indices_follow_graph_declaration(self):
        case = Case.from_dict(numeric_case())
        self.assertEqual(case.variables, ("B", "A", "C", "D"))
        self.assertEqual(case.cards, (4, 2, 1, 2))
        self.assertEqual(case.parents, ((1, 3), (), (0,), ()))
        self.assertEqual(case.topological, (1, 3, 0, 2))
        self.assertEqual(case.sources, ("X", "Y", "@private:D"))
        self.assertEqual(case.explicit_source_count, 2)
        self.assertEqual(case.source_parents, ((1,), (0,), (0, 1), (2,)))
        self.assertEqual(case.source_children, ((1, 2), (0, 2), (3,)))
        self.assertEqual(case.districts, ((0, 1, 2), (3,)))
        self.assertEqual(case.events, ((0, 1, 0, 0), (2, 0, 0, 1)))

    def test_infers_cardinalities_without_renumbering_gaps(self):
        data = numeric_case()
        del data["support"]["cardinalities"]
        case = Case.from_dict(data)
        self.assertEqual(case.cards, (3, 2, 1, 2))
        self.assertEqual(case.events, ((0, 1, 0, 0), (2, 0, 0, 1)))
        self.assertEqual(case.outcomes_for_fingerprint(case.fingerprint, 0), range(3))
        explicit = case.to_dict()
        self.assertEqual(explicit["support"]["cardinalities"], [3, 2, 1, 2])
        self.assertEqual(Case.from_dict(explicit).fingerprint, case.fingerprint)

        large = Case.from_graph(("A",), events=((10**9,),))
        self.assertEqual(large.cards, (10**9 + 1,))
        self.assertFalse(large.matches_fingerprint("0" * 64))

    def test_canonical_round_trip_and_fingerprint(self):
        case = Case.from_dict(numeric_case())
        canonical = case.to_dict()
        self.assertEqual(canonical["version"], 2)
        self.assertEqual(canonical["support"], {
            "order": ["B", "A", "C", "D"],
            "cardinalities": [4, 2, 1, 2],
            "events": [[0, 1, 0, 0], [2, 0, 0, 1]],
        })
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
        case = Case.from_graph(
            ("B", "A", "C", "D"),
            arrows=(("D", "B"), ("A", "B"), ("B", "C")),
            sources={"X": ("C", "A"), "Y": ("B", "C")},
            events=((0, 1, 2, 0), (0, 0, 0, 1)),
            order=("C", "D", "B", "A"),
            cardinalities=(1, 2, 4, 2),
        )
        self.assertEqual(case, Case.from_dict(numeric_case()))
        with self.assertRaisesRegex(ValueError, "must be a sequence"):
            Case.from_graph("A", events=[(0,)])
        with self.assertRaisesRegex(ValueError, "unknown node"):
            Case.from_graph(("A",), arrows=[("A", "B")], events=[(0,)])

    def test_observed_arrow_does_not_share_a_source(self):
        data = numeric_case()
        data["graph"]["observed"][0]["parents"] = ["D"]
        data["graph"]["sources"] = [{"id": "@private:D", "children": ["A", "C"]}]
        case = Case.from_dict(data)
        self.assertEqual(case.districts, ((0,), (1, 2), (3,)))
        self.assertEqual(case.sources, ("@private:D", "@private:B", "@private:D:1"))
        self.assertEqual(case.source_parents, ((1,), (0,), (0,), (2,)))
        self.assertEqual(Case.from_dict(case.to_dict()), case)

    def test_imports_v1_without_changing_its_outcome_indices(self):
        old = legacy_case(["low", "middle", "high", "unused"])
        case = Case.from_dict(old)
        self.assertEqual(case.cards, (4,))
        self.assertEqual(case.events, ((0,), (2,)))
        self.assertEqual(case.to_dict()["support"], {
            "order": ["A"], "cardinalities": [4], "events": [[0], [2]],
        })
        legacy_digest = old_hash(old)
        self.assertTrue(case.matches_fingerprint(legacy_digest))
        self.assertEqual(case.outcomes_for_fingerprint(legacy_digest, 0), tuple(old["graph"]["observed"][0]["outcomes"]))
        self.assertTrue(case.matches_fingerprint(case.fingerprint))
        self.assertEqual(case.outcomes_for_fingerprint(case.fingerprint, 0), range(4))
        clean = Case.from_dict(case.to_dict())
        self.assertEqual(clean.fingerprint, case.fingerprint)
        self.assertFalse(clean.matches_fingerprint(legacy_digest))
        self.assertTrue(clean.matches_fingerprint(old_hash(legacy_case(["0", "1", "2", "3"]))))
        self.assertEqual(clean.outcomes_for_fingerprint(old_hash(legacy_case(["0", "1", "2", "3"])), 0),
                         ("0", "1", "2", "3"))
        with self.assertRaisesRegex(ValueError, "does not match"):
            clean.outcomes_for_fingerprint(legacy_digest, 0)
        self.assertEqual(
            Case.from_graph({"A": ("low", "middle", "high", "unused")}, events=[("low",), ("high",)]),
            case,
        )

    def test_rejects_invalid_inputs(self):
        cases = [
            (("version",), True, "integer 1 or 2"),
            (("version",), 3, "integer 1 or 2"),
            (("graph", "observed"), [], "at least one node"),
            (("graph", "observed", 1, "id"), "B", "duplicate graph id"),
            (("graph", "sources", 1, "id"), "X", "duplicate graph id"),
            (("graph", "sources", 1, "id"), "B", "duplicate graph id"),
            (("graph", "sources", 1, "id"), " ", "nonempty string"),
            (("graph", "sources", 1, "children"), [], "at least one entry"),
            (("graph", "sources", 1, "children"), ["X"], "unknown observed node"),
            (("graph", "sources", 1, "children"), ["B", "B"], "duplicate names"),
            (("graph", "observed", 1, "parents"), ["A"], "directed cycle"),
            (("graph", "observed", 1, "parents"), ["C"], "directed cycle"),
            (("graph", "observed", 1, "parents"), ["D", "D"], "duplicate names"),
            (("graph", "observed", 1, "parents"), ["X"], "unknown observed node"),
            (("support", "order"), ["A", "B", "C", "X"], "list every observed node"),
            (("support", "order"), ["A", "C"], "list every observed node"),
            (("support", "order"), ["A", "B", "B", "C"], "duplicate names"),
            (("support", "cardinalities"), [2, 2], "one size per node"),
            (("support", "cardinalities", 0), 0, "positive integer"),
            (("support", "cardinalities", 0), True, "positive integer"),
            (("support", "cardinalities", 0), 1.0, "positive integer"),
            (("support", "cardinalities", 2), 2, "too small for the support"),
            (("support", "events"), [], "at least one event"),
            (("support", "events", 0), [0], "one outcome per node"),
            (("support", "events", 0, 1), "1", "nonnegative integer outcome"),
            (("support", "events", 0, 3), True, "nonnegative integer outcome"),
            (("support", "events", 0, 3), -1, "nonnegative integer outcome"),
            (("support", "events", 0, 3), 1.0, "nonnegative integer outcome"),
            (("support", "events", 1), [0, 1, 2, 0], "duplicates a support event"),
        ]
        for path, value, message in cases:
            with self.subTest(path=path, value=value):
                data = numeric_case()
                parent = data
                for key in path[:-1]:
                    parent = parent[key]
                parent[path[-1]] = value
                with self.assertRaisesRegex(ValueError, re.escape(message)):
                    Case.from_dict(data)

    def test_rejects_missing_extra_and_duplicate_object_keys(self):
        data = numeric_case()
        del data["graph"]["observed"][0]["parents"]
        with self.assertRaisesRegex(ValueError, "missing parents"):
            Case.from_dict(data)
        data = numeric_case()
        data["graph"]["observed"][0]["outcomes"] = ["0", "1"]
        with self.assertRaisesRegex(ValueError, "unknown fields: outcomes"):
            Case.from_dict(data)
        with self.assertRaisesRegex(ValueError, "duplicate JSON key 'version'"):
            Case.from_json('{"version":2,"version":2}')


if __name__ == "__main__":
    unittest.main()
