"""Tiny independent model oracles for exact, finite support decisions."""

from itertools import combinations, product
import unittest

from classical_supports._decision_grid import Grid
from classical_supports.model import Case
from classical_supports.decision import decide, is_compatible, verify_decision


def case_with_events(names, cards, parents, sources, events, *, declaration=None, order=None):
    """Accept events in names order, and encode a named file in different orders."""
    declaration = names if declaration is None else declaration
    order = names if order is None else order
    positions = {name: i for i, name in enumerate(names)}
    return Case.from_dict({
        "version": 1,
        "graph": {
            "observed": [
                {"id": name,
                 "outcomes": [f"{name}-{i}" for i in range(cards[positions[name]])],
                 "parents": list(parents.get(name, ()))}
                for name in declaration
            ],
            "sources": [{"id": source, "children": list(children)} for source, children in sources],
        },
        "support": {
            "order": list(order),
            "events": [[f"{name}-{e[positions[name]]}" for name in order] for e in sorted(events)],
        },
    })


def all_nonempty_subsets(events):
    for mask in range(1, 1 << len(events)):
        yield frozenset(row for i, row in enumerate(events) if mask & (1 << i))


def attainable_chain_supports():
    """A(U), B(A,V), C(B,W). Binary private roots realize any local output set."""
    local = list(product(range(2), repeat=4))
    worlds = list(product(range(2), repeat=3))
    attainable = set()
    for a, b, c in product(product(range(2), repeat=2), local, local):
        image = set()
        for u, v, w in worlds:
            x = a[u]
            y = b[2 * x + v]
            image.add((x, y, c[2 * y + w]))
        attainable.add(frozenset(image))
    return attainable


def attainable_reentry_supports():
    """A(U), B(A,V), C(B,U). The AB, BC arrows put B between U's recipients."""
    local = list(product(range(2), repeat=4))
    attainable = set()
    for a, b, c in product(product(range(2), repeat=2), local, local):
        image = set()
        for u, v in product(range(2), repeat=2):
            x = a[u]
            y = b[2 * x + v]
            image.add((x, y, c[2 * y + u]))
        attainable.add(frozenset(image))
    return attainable


class DifferentialSupportTests(unittest.TestCase):
    def assert_decision(self, case, compatible):
        for mode, strategy in product(("fraser", "district"), ("lazy", "blockers")):
            with self.subTest(mode=mode, strategy=strategy, events=case.events):
                receipt = decide(case, mode=mode, strategy=strategy)
                self.assertEqual(receipt["status"], "compatible" if compatible else "incompatible")
                self.assertTrue(verify_decision(case, receipt))
                self.assertIs(is_compatible(case, mode=mode, strategy=strategy), compatible)

    def test_unequal_independent_outputs_all_supports(self):
        events = list(product(range(2), range(3)))
        for target in all_nonempty_subsets(events):
            # Two independent roots give precisely a Cartesian product of images.
            want = len(target) == len({a for a, _ in target}) * len({b for _, b in target})
            case = case_with_events("AB", (2, 3), {}, (), target, order="BA")
            self.assert_decision(case, want)

    def test_binary_chain_all_supports(self):
        obtainable = attainable_chain_supports()
        events = list(product(range(2), repeat=3))
        for target in all_nonempty_subsets(events):
            # All conditionally attainable binary sets can be realized using one
            # private bit at each node. Thus absence from this enumeration excludes.
            case = case_with_events("ABC", (2, 2, 2), {"B": "A", "C": "B"}, (),
                                    target, declaration="CAB", order="BCA")
            self.assert_decision(case, target in obtainable)

    def test_reentry_all_small_planted_models(self):
        # A two-label model supplies a positive witness. For this graph the
        # enumeration need not decide supports using larger source alphabets.
        obtainable = attainable_reentry_supports()
        self.assertEqual(len(obtainable), 94)
        for target in sorted(obtainable, key=lambda s: (len(s), sorted(s))):
            case = case_with_events("ABC", (2, 2, 2), {"B": "A", "C": "B"},
                                    (("V", "B"), ("U", "AC")), target,
                                    declaration="CBA", order="BAC")
            self.assert_decision(case, True)

    def test_ternary_output_and_singleton_mediator(self):
        target = {(0, 0, 0), (1, 0, 1), (2, 0, 2)}
        # A constant mediator cannot transmit the root's value to C.
        self.assert_decision(case_with_events("ABC", (3, 1, 3), {"B": "A", "C": "B"},
                                               (), target), False)
        case = case_with_events("ABC", (3, 1, 3), {"B": "A", "C": "B"},
                                (("common", "AC"),), target)
        self.assert_decision(case, True)

    def test_triangle_w_and_w_plus_vacuum(self):
        sources = (("z", "CA"), ("y", "BC"), ("x", "AB"))
        wanted = {(0, 0, 1), (0, 1, 0), (1, 0, 0)}
        for target, result in [(wanted, False), (wanted | {(0, 0, 0)}, True)]:
            case = case_with_events("ABC", (2, 2, 2), {}, sources, target,
                                    declaration="BCA", order="CBA")
            self.assert_decision(case, result)

    def test_required_subsets_exhaustive_on_independent_bits(self):
        outcomes = list(product(range(2), repeat=2))
        for allowed in all_nonempty_subsets(outcomes):
            c = case_with_events("AB", (2, 2), {}, (), allowed)
            for required in [frozenset(), *all_nonempty_subsets(sorted(allowed))]:
                # Any realizing product contains the rectangle of the required
                # projections. That rectangle itself is a satisfying support.
                rectangle = set(product({a for a, _ in required}, {b for _, b in required}))
                if rectangle <= allowed:
                    expected = "compatible" if required == allowed else "requirements-satisfied"
                else:
                    expected = "incompatible"
                for mode, strategy in product(("district", "fraser"), ("eager", "lazy", "blockers")):
                    receipt = decide(c, required=tuple(sorted(required)), mode=mode, strategy=strategy)
                    self.assertEqual(receipt["status"], expected, (allowed, required, mode, strategy))
                    self.assertTrue(verify_decision(c, receipt))

    def test_reentry_partial_forbidden_completions(self):
        # A and C share U; B can receive A and independent private noise.
        # Seven of eight outcomes are allowed and the anchor uses U,V from
        # different district signature rows. Reordering nodes exercises
        # assignment in graph order when checking each blocked fiber.
        allowed = list(product(range(2), repeat=3))[:-1]
        c = case_with_events("ABC", (2, 2, 2), {"B": "A", "C": "B"},
                             (("U", "AC"), ("V", "B")), allowed, declaration="CAB")
        for req in (c.events[::2], c.events[1::2], c.events):
            for mode, strategy in product(("district", "fraser"), ("eager", "lazy", "blockers")):
                receipt = decide(c, required=req, mode=mode, strategy=strategy)
                self.assertTrue(verify_decision(c, receipt))
                self.assertEqual(receipt["status"], "compatible" if req == c.events else "requirements-satisfied")

    def test_four_row_projection_cannot_cap_the_common_source(self):
        # Hidden U and V supply four independent setting values; H supplies
        # a label to A and B. Equal setting outputs agree. Every unequal pair
        # of settings permits all four bit pairs.
        allowed = {(x, y, a, b) for x, y, a, b in product(range(4), range(4), range(2), range(2))
                   if x != y or a == b}
        image = {(x, y, int(h in (0, x + 1)), int(h in (0, y + 1)))
                 for x, y, h in product(range(4), range(4), range(5))}
        self.assertEqual(image, allowed)
        c = case_with_events("XYAB", (4, 4, 2, 2), {}, (("U", "XA"), ("V", "YB"), ("H", "AB")), image)
        self.assertGreaterEqual(Grid(c, "district").source_cards[c.sources.index("H")], 5)
        # A hypothetical four-label realization gives one bit per setting
        # and H-label by perfect agreement. Every pair of columns must
        # contain 00,01,10,11 once and thus each column has two ones.
        columns = list(combinations(range(4), 2))
        for settings in combinations(columns, 4):
            pairs = [set((h in a, h in b) for h in range(4)) for a, b in combinations(settings, 2)]
            self.assertTrue(any(len(values) < 4 for values in pairs))
