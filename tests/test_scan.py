"""Compare streamed native and Python scans with an independent product evaluation."""
from itertools import product
import random
from time import monotonic
import unittest
from unittest.mock import patch

from classical_supports import _scan
from classical_supports._decision_grid import Grid
from classical_supports.model import Case


def make_case(cards, parents, sources, support):
    return Case.from_dict({
        "version": 1,
        "graph": {
            "observed": [
                {"id": name, "outcomes": list(map(str, range(size))), "parents": parents.get(name, [])}
                for name, size in cards.items()
            ],
            "sources": [{"id": str(i), "children": list(children)} for i, children in enumerate(sources)],
        },
        "support": {"order": list(cards), "events": [list(map(str, row)) for row in support]},
    })


def reference(grid, tables, limit):
    bad = []
    checked = 0
    for world in product(*(range(k) for k in grid.source_cards)):
        outputs = {}
        for node in grid.case.topological:
            point = [world[h] for h in grid.case.source_parents[node]] + [outputs[p] for p in grid.case.parents[node]]
            shape = [grid.source_cards[h] for h in grid.case.source_parents[node]] + [
                grid.case.cards[p] for p in grid.case.parents[node]]
            slot = 0
            for coordinate, size in zip(point, shape):
                slot = slot * size + coordinate
            outputs[node] = tables[node][slot]
        e = tuple(outputs[i] for i in range(len(grid.case.cards)))
        checked += 1
        if e not in grid.support:
            bad.append((world, e))
            if len(bad) == limit:
                break
    return bad, checked


class ScannerTests(unittest.TestCase):
    def test_both_paths_on_mixed_directed_inputs_and_boundaries(self):
        allowed = [(0, 2, 0), (1, 0, 1), (1, 1, 1)]
        c = make_case({"C": 2, "B": 3, "A": 2}, {"C": ["A", "B"], "B": ["A"]},
                      ["CA", "B"], allowed)
        rng = random.Random(4317)
        for mode in ("district", "fraser"):
            full = Grid(c, mode)
            for g in (full, Grid(c, mode, required=full.required[:2])):
                for _ in range(3):
                    tables = [[rng.randrange(card) for _ in range(n)]
                              for card, n in zip(c.cards, g.entries)]
                    for size in [1, 3, 17]:
                        want = reference(g, tables, size)
                        for backend in ("python", "numba"):
                            with self.subTest(mode=mode, size=size, backend=backend):
                                got = _scan.scan_worlds(g, tables, batch_size=size, backend=backend)
                                self.assertEqual(got[:2], want)
                                if backend == "numba" and _scan.available():
                                    self.assertEqual(got[2], "numba")

    def test_more_than_one_chunk(self):
        allowed = [(a, b, 0) for a in range(8) for b in range(7)]
        c = make_case({"A": 8, "B": 7, "C": 3}, {}, [], allowed)
        g = Grid(c, "fraser")
        tables = [[0] * n for n in g.entries]
        for backend in ("python", "numba"):
            result = _scan.scan_worlds(g, tables, batch_size=3, backend=backend)
            self.assertEqual(result[:2], ([], 56**3))
        tables[2][-1] = 1
        expected = ([((0, 0, 55), (0, 0, 1)), ((0, 1, 55), (0, 0, 1))], 112)
        for backend in ("python", "numba"):
            self.assertEqual(_scan.scan_worlds(g, tables, batch_size=2, backend=backend)[:2], expected)

    def test_sparse_membership_and_arbitrary_precision_fallback(self):
        for count in (17, 65):
            cards = {f"N{i}": 2 for i in range(count)}
            c = make_case(cards, {}, [list(cards)], [(0,) * count, (1,) * count])
            g = Grid(c, "fraser")
            tables = [[0, 1]] * count
            rows, checked, actual = _scan.scan_worlds(g, tables, batch_size=1, backend="numba")
            self.assertEqual((rows, checked), ([], 2))
            if count == 65:
                self.assertEqual(actual, "python")

    def test_deadline_and_tiny_auto_path(self):
        c = make_case({"A": 2}, {}, [], [(0,), (1,)])
        g = Grid(c, "district")
        with patch.object(_scan, "_kernel", side_effect=AssertionError("unexpected cold JIT")):
            self.assertEqual(_scan.scan_worlds(g, [[0, 1]], batch_size=1)[2], "python")
            with self.assertRaises(TimeoutError):
                _scan.scan_worlds(g, [[0, 1]], batch_size=1, deadline=monotonic()-1)
            with patch.object(_scan, "_warmed", False):
                result = _scan.scan_worlds(g, [[0, 1]], batch_size=1, backend="numba",
                                           deadline=monotonic()+2)
                self.assertEqual(result[2], "python")
