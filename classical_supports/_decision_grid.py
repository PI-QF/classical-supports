"""Source-label domains, response entries and original-graph evaluation."""

from itertools import product
from math import prod


class Grid:
    def __init__(self, case, mode, required=None):
        self.case = case
        self.support = set(case.events)
        self.forbidden_count = prod(case.cards) - len(self.support)
        self.required = case.events if required is None else required
        anchors = [[0] * len(case.sources) for _ in self.required]
        cards = [1] * len(case.sources)
        if mode == "fraser":
            cards = [max(1, len(self.required))] * len(case.sources)
            anchors = [[i] * len(cards) for i in range(len(self.required))]
        else:
            for district in case.districts:
                scope = sorted(set(district).union(*(case.parents[v] for v in district)))
                sources = sorted({h for v in district for h in case.source_parents[v]})
                groups = [(scope, [s for s in sources if len(case.source_children[s]) > 1])]
                for v in district:
                    private = [s for s in case.source_parents[v] if len(case.source_children[s]) == 1]
                    if private:
                        # One root requests a reachable output. All other private
                        # roots of this node can be constant.
                        groups.append(((v,), private[:1]))
                for key, group in groups:
                    if not group:
                        continue
                    projected = [tuple(e[v] for v in key) for e in self.required]
                    row_ids = {row: i for i, row in enumerate(sorted(set(projected)))}
                    for h in group:
                        cards[h] = max(1, len(row_ids))
                        for a, row in zip(anchors, projected):
                            a[h] = row_ids[row]
        self.source_cards = tuple(cards)
        self.anchors = anchors
        self.world_count = prod(cards)
        self.widths = [(c - 1).bit_length() for c in case.cards]
        self.entries = []
        self.bases = []
        self.nvars = 0
        for v, width in enumerate(self.widths):
            shape = tuple(cards[s] for s in case.source_parents[v]) + tuple(
                case.cards[p] for p in case.parents[v])
            count = prod(shape)
            self.entries.append(count)
            self.bases.append(self.nvars + 1)
            self.nvars += width * count

    def worlds(self):
        return product(*(range(c) for c in self.source_cards))

    def slot(self, v, world, event):
        index = 0
        for h in self.case.source_parents[v]:
            index = index*self.source_cards[h] + world[h]
        for p in self.case.parents[v]:
            index = index*self.case.cards[p] + event[p]
        return index

    def literals(self, v, world, event):
        width = self.widths[v]
        base = self.bases[v] + width*self.slot(v, world, event)
        return [base+i if (event[v] >> i) & 1 else -(base+i) for i in range(width)]

    def axioms(self):
        # Require each bit word to be at most c-1. Only a zero bit of c-1 can
        # witness the first differing bit of a word above that bound.
        for v, c in enumerate(self.case.cards):
            width, upper = self.widths[v], c-1
            if (1 << width) == c:
                continue
            for slot in range(self.entries[v]):
                base = self.bases[v] + width*slot
                for i in range(width):
                    if not (upper >> i) & 1:
                        yield [-(base+i)] + [
                            -(base+j) if (upper >> j) & 1 else base+j
                            for j in range(i+1, width)]
        for world, event in zip(self.anchors, self.required):
            for v in range(len(self.entries)):
                for lit in self.literals(v, world, event):
                    yield [lit]

    def cut(self, world, event):
        return [-lit for v in range(len(self.entries)) for lit in self.literals(v, world, event)]

    def decode(self, model):
        positive = {lit for lit in model if lit > 0}
        return [[sum((base+i in positive) << i for i in range(width))
                 for base in (self.bases[v]+slot*width for slot in range(self.entries[v]))]
                for v, width in enumerate(self.widths)]

    def evaluate(self, tables, world):
        event = [0] * len(self.entries)
        for v in self.case.topological:
            event[v] = tables[v][self.slot(v, world, event)]
        return tuple(event)
