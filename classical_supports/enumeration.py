"""Enumerate finite supports modulo independent outcome and graph relabelings.

Event IDs are row-major mixed-radix integers, with the last party varying
fastest. Support IDs are base-prod(cards) numbers with one digit per event.
The support size is part of the encoding, even when the first digit is zero.
"""
from collections import Counter, defaultdict
from dataclasses import replace
from functools import cached_property
from itertools import combinations, permutations, product, repeat
from math import comb, factorial, prod
from operator import index


class EnumerationLimit(RuntimeError):
    """The requested candidate or graph permutation pool exceeds its bound."""


def _pack(digits, radices):
    result = 0
    for digit, radix in zip(digits, radices, strict=True):
        digit = index(digit)
        if not 0 <= digit < radix:
            raise ValueError("digit outside its alphabet")
        result = result * radix + digit
    return result


def _unpack(number, radices):
    number = index(number)
    digits = []
    for radix in reversed(radices):
        number, remainder = divmod(number, radix)
        digits.append(remainder)
    if number:
        raise ValueError("integer outside its encoding range")
    return tuple(reversed(digits))


def product_support_test(two_column_mat):
    """Whether the binary relation is the product of its two projections."""
    pairs = {tuple(row) for row in two_column_mat}
    return len(pairs) == len({a for a, _ in pairs}) * len({b for _, b in pairs})


def does_this_dsep_rule_out_this_support(ab, C, s):
    a, b = ab
    fibers = defaultdict(set)
    for row in s:
        fibers[tuple(row[i] for i in C)].add((row[a], row[b]))
    return any(not product_support_test(pairs) for pairs in fibers.values())


def does_this_esep_rule_out_this_support(ab, C, D, s):
    rows = tuple(s)
    if not rows:
        return False
    return (all(all(row[i] == rows[0][i] for i in D) for row in rows)
            and does_this_dsep_rule_out_this_support(ab, C, rows))


def satisfies_perfect_predictions(events, relations):
    rules = [(output, tuple(predictors), {}) for output, predictors in relations]
    for row in events:
        for output, predictors, mapping in rules:
            key = tuple(row[i] for i in predictors)
            if key in mapping and mapping[key] != row[output]:
                return False
            mapping[key] = row[output]
    return True


def _check_combinations(pool, k, limit, kind):
    if limit is None:
        return
    # Stop before constructing an enormous binomial coefficient.
    count = 1
    for i in range(1, min(k, pool - k) + 1):
        count = (count * (pool + 1 - i)) // i
        if count > limit:
            break
    if count > limit:
        raise EnumerationLimit(f"{kind} candidate combinations exceed limit {limit}")


def _column_orders(cards):
    """Cardinality-preserving permutations in lexicographic order."""
    by_card = defaultdict(list)
    for i, card in enumerate(cards):
        by_card[card].append(i)

    prefix = []
    used = set()
    stack = [iter(by_card[cards[0]])]
    while stack:
        chosen = next(stack[-1], None)
        if chosen is None:
            stack.pop()
            if prefix:
                used.remove(prefix.pop())
        elif chosen not in used:
            prefix.append(chosen)
            if len(prefix) == len(cards):
                yield tuple(prefix)
                prefix.pop()
            else:
                used.add(chosen)
                stack.append(iter(by_card[cards[len(prefix)]]))


def _preserves_graph(case):
    arcs = {(p, c) for c, parents in enumerate(case.parents) for p in parents}
    facets = Counter(tuple(sorted(children)) for children in case.source_children)
    def preserves(perm):
        return (tuple(sorted(perm)) == tuple(range(len(case.cards))) and
                tuple(case.cards[i] for i in perm) == case.cards and
                {(perm[p], perm[c]) for p, c in arcs} == arcs and
                Counter(tuple(sorted(perm[i] for i in edge)) for edge in case.source_children) == facets)
    return preserves


def graph_automorphisms(case, *, max_permutations=1_000_000):
    """Permute observed parties preserving arrows, cardinalities and source incidences."""
    counts = Counter()
    pool = 1
    for card in case.cards:
        counts[card] += 1
        pool *= counts[card]
        if max_permutations is not None and pool > max_permutations:
            raise EnumerationLimit("graph permutation limit")
    preserves = _preserves_graph(case)
    for perm in _column_orders(case.cards):
        if preserves(perm):
            yield perm


class SupportCatalogue:
    """A fixed-size catalogue. Supply a group of allowed party permutations."""
    def __init__(self, cards, n, *, visible_automorphisms=(), pp_relations=()):
        self.cards = tuple(map(index, cards))
        self.n = index(n)
        if not self.cards or min(self.cards) < 1 or self.n < 0:
            raise ValueError("need positive alphabet sizes and nonnegative support size")
        self.volume = prod(self.cards)
        self.identity = tuple(range(len(self.cards)))
        perms = [tuple(map(index, p)) for p in visible_automorphisms]
        if any(tuple(sorted(p)) != self.identity for p in perms):
            raise ValueError("a party permutation must contain every party once")
        self.internal = tuple(p for p in perms if tuple(self.cards[i] for i in p) == self.cards) or (self.identity,)
        self.pp = tuple((index(i), tuple(map(index, parents))) for i, parents in pp_relations)
        self._canonical = {}

    def event(self, label):
        return _unpack(label, self.cards)

    def event_id(self, row):
        return _pack(row, self.cards)

    def labels(self, support_id):
        value = index(support_id)
        digits = []
        for _ in range(self.n):
            value, digit = divmod(value, self.volume)
            digits.append(digit)
        if value:
            raise ValueError("integer outside its encoding range")
        return tuple(reversed(digits))

    def support_id(self, labels):
        return _pack(labels, repeat(self.volume, self.n))

    @cached_property
    def _small_group(self):
        # Reuse compact substitution tables only if the allocation is small.
        # Large alphabets use first-appearance search on the rows actually used.
        limit = 65536 // self.volume
        count = 1
        for card in self.cards:
            if card > 9:
                return ()
            count *= factorial(card)
            if count > limit:
                return ()
        events = tuple(self.event(x) for x in range(self.volume))
        return tuple(tuple(self.event_id(p[v] for p, v in zip(substitutions, row)) for row in events)
                     for substitutions in product(*(permutations(range(c)) for c in self.cards)))

    def _canonical_labels(self, labels):
        if not labels:
            return ()
        if all(c == 2 for c in self.cards):
            # Some event maps to zero in the numerical minimum. Fixing its
            # image fixes every binary flip, so only n masks are necessary.
            return min(tuple(sorted(x ^ anchor for x in labels)) for anchor in labels)
        if len(set(labels)) == self.volume == len(labels):
            return tuple(range(self.volume))
        if len(self.cards) == 1:
            # Put the most frequent symbol first when an adapter supplies
            # duplicate rows. Ordinary supports have one copy of every symbol.
            counts = sorted(Counter(labels).values(), reverse=True)
            return tuple(i for i, count in enumerate(counts) for _ in range(count))
        if self._small_group:
            return min(tuple(sorted(image[x] for x in labels)) for image in self._small_group)
        rows = tuple(self.event(x) for x in labels)
        # For a fixed ordering of rows, the smallest outcome labeling numbers
        # each column by first appearance. Choose the lexicographically least
        # attainable next row at each step; branch only on ties.
        def next_rows(remaining, maps):
            least = None
            choices = []
            for i in remaining:
                codes = tuple(mapping.get(v, len(mapping)) for mapping, v in zip(maps, rows[i]))
                if least is None or codes < least:
                    least, choices = codes, [i]
                elif codes == least:
                    choices.append(i)
            # If the columns still distinguishing candidate rows have only
            # fresh, unique symbols across the remainder, such rows are twins.
            fresh = [{rows[i][j] for i in remaining}.isdisjoint(maps[j])
                     and len({rows[i][j] for i in remaining}) == len(remaining)
                     for j in range(len(maps))]
            seen = set()
            for i in choices:
                signature = tuple(v for v, ignore in zip(rows[i], fresh) if not ignore)
                if signature in seen:
                    continue
                seen.add(signature)
                extended = [m if v in m else {**m, v: len(m)} for m, v in zip(maps, rows[i])]
                yield self.event_id(least), tuple(j for j in remaining if j != i), extended

        # Explicit DFS keeps the input support size independent of Python's
        # recursion limit. Prune a prefix already larger than the best leaf.
        best = None
        prefix = []
        stack = [next_rows(tuple(range(len(rows))), [{} for _ in self.cards])]
        while stack:
            choice = next(stack[-1], None)
            if choice is None:
                stack.pop()
                if prefix:
                    prefix.pop()
                continue
            label, remaining, maps = choice
            prefix.append(label)
            if best is None or tuple(prefix) <= best[:len(prefix)]:
                if remaining:
                    stack.append(next_rows(remaining, maps))
                    continue
                best = tuple(prefix)
            prefix.pop()
        return best

    def canonical_outcomes(self, number):
        number = index(number)
        if number not in self._canonical:
            self._canonical[number] = self.support_id(self._canonical_labels(self.labels(number)))
        return self._canonical[number]

    def party_image(self, number, perm):
        # Match numpy.transpose(perm).ravel() as an event substitution:
        # a new-coordinate event at the current index is restored to old order.
        inverse = sorted(range(len(perm)), key=perm.__getitem__)
        rows = (self.event(k) for k in self.labels(number))
        return self.support_id(sorted(self.event_id(tuple(row[j] for j in inverse)) for row in rows))

    def internal_orbit(self, number):
        return tuple(sorted({self.party_image(number, perm) for perm in self.internal}))

    def canonical(self, number):
        return min(map(self.canonical_outcomes, self.internal_orbit(number)))

    @cached_property
    def external(self):
        return tuple(_column_orders(self.cards))

    def external_orbit(self, number):
        return tuple(self.canonical_outcomes(self.party_image(number, perm)) for perm in self.external)

    def coherent(self, numbers):
        """Choose one common party permutation for the entire family of supports."""
        numbers = tuple(numbers)
        if not numbers or len(self.external) == 1:
            return numbers
        columns = [self.external_orbit(n) for n in numbers]
        return min(tuple(sorted(row)) for row in zip(*columns))

    def candidates(self, *, include_full=True, max_candidates=None, max_events_per_support=10_000):
        """Yield sorted representatives. The bound counts seeded raw combinations."""
        if self.n == 0 or self.n > self.volume or (self.n == self.volume and not include_full and self.n != 1):
            return
        if max_events_per_support is not None and self.n > max_events_per_support:
            raise EnumerationLimit(f"support has {self.n} events; limit is {max_events_per_support}")
        if max_candidates is not None and max_candidates < 1:
            raise EnumerationLimit("a nonempty candidate pool requires a positive limit")
        if self.n == 1:
            yield 0
            return
        if self.n == self.volume:
            rows = tuple(range(self.volume))
            if satisfies_perfect_predictions(tuple(map(self.event, rows)), self.pp):
                yield self.support_id(rows)
            return
        # The first-appearance canonical labeling uses at most n symbols in
        # each column, and always uses an initial segment of that alphabet.
        active = tuple(min(c, self.n) for c in self.cards)
        _check_combinations(prod(active) - 1, self.n - 1, max_candidates, "zero-anchored")
        seen = set()
        events = (range(1, self.volume) if active == self.cards else
                  (self.event_id(_unpack(x, active)) for x in range(1, prod(active))))
        for tail in combinations(events, self.n - 1):
            n = self.support_id((0, *tail))
            outcome = self.support_id(self._canonical_labels((0, *tail)))
            if outcome == n:
                self._canonical[n] = n
                least = self.canonical(outcome)
                if least not in seen:
                    seen.add(least)
                    rows = tuple(self.event(x) for x in self.labels(least))
                    if satisfies_perfect_predictions(rows, self.pp):
                        yield least


def _ancestral_parents(case):
    n = len(case.cards)
    return tuple(tuple((*case.parents[i], *(n+s for s in case.source_parents[i])))
                 for i in range(n)) + ((),)*len(case.sources)


def _separated(parents, endpoints, conditioning, deleted):
    a, b = endpoints
    ancestors = {a, b, *conditioning}
    todo = list(ancestors)
    moral = defaultdict(set)
    while todo:
        node = todo.pop()
        family = [p for p in parents[node] if p not in deleted]
        for p in family:
            if p not in ancestors:
                ancestors.add(p)
                todo.append(p)
        for x, y in combinations([node, *family], 2):
            moral[x].add(y)
            moral[y].add(x)
    reached = {a}
    todo = [a]
    while todo and b not in reached:
        fresh = moral[todo.pop()] - reached - set(conditioning)
        reached.update(fresh)
        todo.extend(fresh)
    return b not in reached


def separation_relations(case, *, include_deletions=True, max_checks=1_000_000):
    """Return elementary d/e-separations (endpoints, conditioned, deleted).

    After deletion, moralize the ancestor subgraph of endpoints and conditioning
    nodes, including the independent latent roots, and check connectivity.
    """
    n = len(case.cards)
    if n < 2:
        return ()
    checks = comb(n, 2) * (3 if include_deletions else 2)**(n-2)
    if max_checks is not None and checks > max_checks:
        raise EnumerationLimit(f"need {checks} separation queries; limit is {max_checks}")
    parents = _ancestral_parents(case)
    result = []
    for a, b in combinations(range(n), 2):
        other = [i for i in range(n) if i not in (a, b)]
        for choices in product(range(3 if include_deletions else 2), repeat=len(other)):
            conditioning = tuple(j for j, tag in zip(other, choices) if tag == 1)
            deleted = tuple(j for j, tag in zip(other, choices) if tag == 2)
            if _separated(parents, (a, b), conditioning, deleted):
                result.append(((a, b), conditioning, deleted))
    return tuple(sorted(result, key=lambda r: (len(r[2]), r)))


def classify_supports(case, n, *, symmetry='graph', beyond=None, visible_automorphisms=None,
                      pp_relations=(), esep_relations=None, max_candidates=1_000_000,
                      max_separation_checks=1_000_000, max_permutations=1_000_000,
                      max_events_per_support=10_000, **decision_options):
    """Yield (support ID, status, reason) at one support size for the named graph.

    'none' keeps all labelings, 'outcomes' quotients independent alphabet
    permutations, and 'graph' also quotients graph automorphisms. A beyond
    filter removes supports already excluded by the specified criterion.
    """
    from .decision import DecisionInconclusive, is_compatible
    if symmetry not in ('none', 'outcomes', 'graph') or beyond not in (None, 'dsep', 'esep'):
        raise ValueError("unknown symmetry or beyond filter")
    if 'required' in decision_options:
        raise ValueError("catalogue decisions require every event in the candidate support")
    n = index(n)
    if n < 0:
        raise ValueError("negative support size")
    if n == 0 or n > prod(case.cards):
        return
    if max_events_per_support is not None and n > max_events_per_support:
        raise EnumerationLimit(f"support has {n} events; limit is {max_events_per_support}")
    pp_relations = tuple((index(i), tuple(sorted(map(index, parents)))) for i, parents in pp_relations)
    if any(j < 0 or j >= len(case.cards) for i, parents in pp_relations for j in (i, *parents)):
        raise ValueError("perfect prediction variable outside graph")
    # Only graph-derived separations can determine a verdict.
    if esep_relations is None:
        seps = separation_relations(case, max_checks=max_separation_checks)
    else:
        parents = _ancestral_parents(case)
        supplied = set()
        for count, (ab, c, d) in enumerate(esep_relations, 1):
            if max_separation_checks is not None and count > max_separation_checks:
                raise EnumerationLimit("supplied separation query limit")
            ab, c, d = (tuple(sorted(map(index, group))) for group in (ab, c, d))
            indices = (*ab, *c, *d)
            if (len(ab) != 2 or len(set(indices)) != len(indices)
                    or any(i < 0 or i >= len(case.cards) for i in indices)
                    or not _separated(parents, ab, c, d)):
                raise ValueError("supplied relation is not a graph separation")
            supplied.add((ab, c, d))
        seps = tuple(sorted(supplied, key=lambda r: (len(r[2]), r)))
    if symmetry != 'graph':
        visible_automorphisms = ()
    else:
        if visible_automorphisms is None:
            group = graph_automorphisms(case, max_permutations=max_permutations)
        else:
            requested = {tuple(p) for p in visible_automorphisms}
            identity = tuple(range(len(case.cards)))
            requested.add(identity)
            if max_permutations is not None and len(requested) > max_permutations:
                raise EnumerationLimit("supplied permutation limit")
            if (not all(map(_preserves_graph(case), requested)) or
                    any(tuple(p[j] for j in q) not in requested for p in requested for q in requested)):
                raise ValueError("expected a subgroup of the graph automorphisms")
            group = sorted(requested)
        def preserves_queries(p):
            def image(group):
                return tuple(sorted(p[j] for j in group))
            return (all((p[i], image(parents)) in pp_set for i, parents in pp_set) and
                    (esep_relations is None or all((image(ab), image(c), image(d)) in sep_set
                                                   for ab, c, d in sep_set)))
        pp_set, sep_set = set(pp_relations), set(seps)
        visible_automorphisms = (p for p in group if preserves_queries(p))
    catalog = SupportCatalogue(case.cards, n, visible_automorphisms=visible_automorphisms,
                               pp_relations=pp_relations)
    if symmetry == 'none':
        _check_combinations(catalog.volume, catalog.n, max_candidates, "labelled")
        numbers = map(catalog.support_id, combinations(range(catalog.volume), catalog.n))
    else:
        numbers = catalog.candidates(max_candidates=max_candidates, max_events_per_support=max_events_per_support)
    for number in numbers:
        rows = tuple(catalog.event(x) for x in catalog.labels(number))
        if symmetry == 'none' and not satisfies_perfect_predictions(rows, catalog.pp):
            continue
        reason = next(('esep' if len(d) else 'dsep' for ab, c, d in seps
                       if does_this_esep_rule_out_this_support(ab, c, d, rows)), None)
        if reason:
            if beyond != 'esep' and beyond != reason:
                yield number, 'incompatible', reason
        else:
            try:
                feasible = is_compatible(replace(case, events=rows), **decision_options)
            except DecisionInconclusive:
                yield number, 'unknown', 'decision'
            else:
                yield number, 'compatible' if feasible else 'incompatible', 'decision'


def classify_graph_supports(observed, n, *, cardinalities, arrows=(), sources=None, **options):
    """Classify one size directly from a named graph and its ordered cardinalities."""
    from .model import Case
    names = tuple(observed)
    cards = tuple(cardinalities)
    graph = Case.from_graph(names, cardinalities=cards, arrows=arrows, sources=sources,
                            events=[(0,) * len(names)])
    yield from classify_supports(graph, n, **options)
