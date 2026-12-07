"""A compact CNF for complete forbidden outcomes via Cartesian district fibers."""

from itertools import product
from math import prod


class FiberBudget(ValueError):
    pass


class FiberSystem:
    def __init__(self, grid, limit, tick=lambda: None):
        self.grid = grid
        case = grid.case
        self.nvars = grid.nvars
        self.coverage = []
        self.rows = {}
        self.roots = []
        scopes, positives = [], []
        for district in case.districts:
            scope = sorted(set(district).union(*(case.parents[v] for v in district)))
            scopes.append(scope)
            positives.append({tuple(e[v] for v in scope) for e in grid.required})
            self.roots.append(sorted({s for v in district for s in case.source_parents[v]}))
        missing = prod(case.cards) - len(grid.support)
        if missing > limit:
            raise FiberBudget("forbidden-row limit")
        self.size = missing
        if missing == 0:
            return
        for f in product(*(range(c) for c in case.cards)):
            tick()
            if f in grid.support:
                continue
            clause = []
            for d, scope in enumerate(scopes):
                row = tuple(f[v] for v in scope)
                if row in positives[d]:
                    continue  # Its required anchor makes this fiber nonempty.
                key = d, row
                if key not in self.rows:
                    self.size += prod(grid.source_cards[s] for s in self.roots[d])
                    if self.size > limit or self.nvars >= 2**31-2:
                        raise FiberBudget("district clause or selector limit")
                    self.nvars += 1
                    # The complete representative supplies every observed-parent
                    # argument to the responses of this district.
                    self.rows[key] = self.nvars, f
                clause.append(self.rows[key][0])
            self.coverage.append(clause)

    def local_worlds(self, d):
        roots = self.roots[d]
        world = [0] * len(self.grid.source_cards)
        for digits in product(*(range(self.grid.source_cards[h]) for h in roots)):
            for h, i in zip(roots, digits):
                world[h] = i
            yield world

    def axioms(self):
        yield from self.grid.axioms()
        yield from self.coverage
        for (d, _), (selector, event) in self.rows.items():
            for world in self.local_worlds(d):
                yield [-selector] + [-lit for v in self.grid.case.districts[d]
                                     for lit in self.grid.literals(v, world, event)]

    def validates(self, tables, tick=lambda: None):
        """Test the physical table itself; the solver's selector settings are unnecessary."""
        empty = set()
        for (d, _), (selector, event) in self.rows.items():
            for world in self.local_worlds(d):
                tick()
                if all(tables[v][self.grid.slot(v, world, event)] == event[v]
                       for v in self.grid.case.districts[d]):
                    break
            else:
                empty.add(selector)
        return all(any(s in empty for s in clause) for clause in self.coverage)
