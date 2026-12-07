"""Sparse mixed-domain response contexts compatible with QPC's historical receipts.

The diagonal order, observed-first context order and exactly-one clause variable
numbering are part of this codec. Slots first mentioned in a cut are allocated
in its observed-node order. Unmentioned responses take outcome zero.
"""

from itertools import combinations


TAG = "sparse-qpc-v1"


class SparseLimit(ValueError):
    pass


def context(grid, v, world, event):
    code = 0
    for p in grid.case.parents[v]:
        code = code * grid.case.cards[p] + event[p]
    for h in grid.case.source_parents[v]:
        code = code * grid.source_cards[h] + world[h]
    return code


def evaluate(grid, table, world):
    event = [0] * len(grid.entries)
    for v in grid.case.topological:
        slot = context(grid, v, world, event)
        event[v] = table.get((v, slot), 0)
    return tuple(event)


def parse_model(grid, encoded, limit):
    if type(encoded) is not list or len(encoded) > limit:
        return None
    table = {}
    previous = (-1, -1)
    for item in encoded:
        if type(item) is not list or len(item) != 3 or any(type(x) is not int for x in item):
            return None
        node, slot, value = item
        if (not 0 <= node < len(grid.entries) or not 0 <= slot < grid.entries[node]
                or not 0 < value < grid.case.cards[node] or (node, slot) <= previous):
            return None
        table[node, slot] = value
        previous = node, slot
    return table


class SparseFormula:
    def __init__(self, grid, max_entries):
        self.grid = grid
        self.case = grid.case
        self.source_cards = grid.source_cards
        self.support = grid.support
        self.max_entries = max_entries
        self.nvars = 0
        self.contexts = {}
        self.base = []
        for world, event in zip(grid.anchors, grid.required):
            self.base.extend([literal] for literal in self._literals(world, event))

    def axioms(self):
        return iter(self.base)

    def _allocate(self, key, card):
        if len(self.contexts) >= self.max_entries:
            raise SparseLimit("response-entry limit")
        start = self.nvars + 1
        self.nvars += (1 if card == 2 else card) + (card-1 if card > 4 else 0)
        if self.nvars >= 2**31-1 or self.nvars > max(1024, 4 * self.max_entries):
            raise SparseLimit("SAT variable limit")
        self.contexts[key] = start
        if card == 2:
            return start
        values = list(range(start, start+card))
        self.base.append(values)
        if card <= 4:
            self.base.extend([-a, -b] for a, b in combinations(values, 2))
        else:
            first = start+card
            self.base.append([-values[0], first])
            for i in range(1, card-1):
                self.base.extend(([-values[i], first+i], [-(first+i-1), first+i],
                                  [-values[i], -(first+i-1)]))
            self.base.append([-values[-1], -(first+card-2)])
        return start

    def _literals(self, world, event):
        for v, value in enumerate(event):
            card = self.case.cards[v]
            if card > 1:
                key = v, context(self.grid, v, world, event)
                start = self.contexts.get(key)
                if start is None:
                    start = self._allocate(key, card)
                yield (-start if value == 0 else start) if card == 2 else start+value

    def cut(self, world, event):
        return [-literal for literal in self._literals(world, event)]

    def decode(self, model):
        positive = {lit for lit in model if lit > 0}
        table = {}
        for key, start in self.contexts.items():
            card = self.case.cards[key[0]]
            value = (int(start in positive) if card == 2 else
                     next(i for i in range(card) if start+i in positive))
            if value:
                table[key] = value
        return table

    def evaluate(self, table, world):
        return evaluate(self.grid, table, world)

    def scan(self, table, batch_size, tick):
        bad = []
        checked = 0
        for world in self.grid.worlds():
            if checked % 128 == 0:
                tick()
            checked += 1
            event = self.evaluate(table, world)
            if event not in self.support:
                bad.append((world, event))
                if len(bad) == batch_size:
                    break
        tick()
        return bad, checked, "python-sparse"
