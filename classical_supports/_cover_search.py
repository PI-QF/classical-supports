"""Finite named-layout enumeration and weighted set cover."""
from functools import lru_cache
from itertools import combinations, islice, product
from math import prod

from ._cover_ir import project_blocks


def conflict(layout, values):
    """Name two conflicting response entries, once every direct parent is known."""
    entries = {}
    case = layout.case
    for site, value in values.items():
        node = site[0]
        parents = layout.parent_sites(site)
        if any(p not in values for p in parents):
            continue
        draws = dict(layout.draws(site))
        key = (node, tuple(draws[s] for s in case.source_parents[node]),
               tuple(values[p] for p in parents))
        if key in entries and entries[key][1] != value:
            return entries[key][0], site
        entries[key] = (site, value)
    return None


def roots(layout, max_anchors, max_root_literals, max_roots, max_proposals, limits):
    case = layout.case
    nodes = range(len(case.cards))
    max_anchors = min(max_anchors, max_root_literals, len(case.events))
    frequency = [{v: 0 for v in range(case.cards[n])} for n in nodes]
    for event in case.events:
        for n in nodes:
            frequency[n][event[n]] += 1
    # Give every anchor count a share before spending the bound on projections.
    proposals = 0
    for width in range(max_anchors, 0, -1):
        visited = set()
        quota = max(1, (max_roots + max_anchors - 1) // max_anchors)
        for literals in range(width, min(max_root_literals, width*len(nodes)) + 1):
            for anchors in combinations(case.events, width):
                choices = []
                for anchor in anchors:
                    # Try the least frequent anchor symbols first (e.g. the one
                    # in each W event). Lexicographic order resolves ties.
                    rank = sorted(nodes, key=lambda n: (frequency[n][anchor[n]], n))
                    choices.append(tuple(sel for size in range(1, min(len(nodes), literals-width+1)+1)
                                         for sel in islice(combinations(rank, size), quota)))
                for projections in product(*choices):
                    if proposals >= max_proposals:
                        limits.add('max_proposals')
                        return
                    proposals += 1
                    if sum(map(len, projections)) != literals:
                        continue
                    event = []
                    factors = []
                    for draw, (anchor, selection) in enumerate(zip(anchors, projections)):
                        world = (draw,) * len(case.sources)
                        factors.append(tuple(sorted((n, anchor[n]) for n in selection)))
                        event.extend((layout.site(n, world), anchor[n]) for n in selection)
                    key = tuple(sorted(event)), tuple(sorted(factors))
                    if key in visited:
                        continue
                    visited.add(key)
                    yield key
                    if len(visited) >= quota:
                        limits.add('root_quota_per_anchor_count')
                        break
                if len(visited) >= quota:
                    break
            if len(visited) >= quota:
                break


def layouts(layout, root, max_worlds, max_sites, limits):
    case = layout.case
    fixed = set(dict(root))
    domains = [set() for _ in case.sources]
    for site in fixed:
        for source, label in layout.draws(site):
            domains[source].add(label)
    options = [sorted(d or {0}) for d in domains]
    # Always offer the root and its directed predecessors on their own.
    initial = layout.closure(fixed)
    seen = set()
    if len(initial) > max_sites:
        limits.add('max_layout_sites')
    else:
        yield initial
        seen.add(initial)
    all_sites = set(fixed)
    if prod(map(len, options)) > max_worlds:
        limits.add('max_worlds')
    for world in islice(product(*options), max_worlds):
        sites = fixed | {layout.site(n, world) for n in range(len(case.cards))}
        all_sites.update(sites)
        sites = layout.closure(sites)
        if len(sites) > max_sites:
            limits.add('max_layout_sites')
        elif sites not in seen:
            yield sites
            seen.add(sites)
    if len(all_sites) > max_sites:
        limits.add('max_layout_sites')
    if len(all_sites) <= max_sites:
        sites = layout.closure(all_sites)
        if len(sites) <= max_sites and sites not in seen:
            yield sites


def covers_on(layout, sites, root, probability, smooth, support, options, limits):
    case = layout.case
    fixed = dict(root)
    free = tuple(s for s in sites if s not in fixed)
    if prod(case.cards[s[0]] for s in free) > options['max_assignments']:
        limits.add('max_assignments')
        return None
    cells = []
    for outputs in product(*(range(case.cards[s[0]]) for s in free)):
        values = dict(fixed)
        values.update(zip(free, outputs))
        if not conflict(layout, values):
            cells.append(values)
    if not cells:
        return []
    hits = {}
    for site in sites:
        for v in {cell[site] for cell in cells}:
            hits[site, v] = sum(1 << i for i, c in enumerate(cells) if c[site] == v)
    all_cells = (1 << len(cells)) - 1
    rows = {}
    if options['max_cylinder'] < len(sites):
        limits.add('max_cylinder')
    tested = 0
    interpretations = 0
    for size in range(1, min(options['max_cylinder'], len(sites)) + 1):
        for selection in combinations(sites, size):
            for outputs in product(*[(fixed[s],) if s in fixed else range(case.cards[s[0]]) for s in selection]):
                tested += 1
                if tested > options['max_candidates']:
                    limits.add('max_candidates')
                    break
                event = tuple(sorted(zip(selection, outputs)))
                mask = all_cells
                for literal in event:
                    mask &= hits.get(literal, 0)
                if mask:
                    for placement in layout.placements(event):
                        interpretations += 1
                        if interpretations > options['max_interpretations']:
                            limits.add('max_interpretations')
                            break
                        term = project_blocks(placement)
                        if all(support(f) for f in term):
                            continue
                        score = probability(term), smooth(term), len(event)
                        if mask not in rows or score < rows[mask][0]:
                            rows[mask] = (score, event, term, placement)
                if interpretations > options['max_interpretations']:
                    break
            if tested > options['max_candidates'] or interpretations > options['max_interpretations']:
                break
        if tested > options['max_candidates'] or interpretations > options['max_interpretations']:
            break
    return minimum_cover(rows, all_cells, options['max_states'], limits)


def minimum_cover(rows, universe, max_states, limits):
    choices = list(rows)
    union = 0
    for choice in choices:
        union |= choice
    if union != universe:
        return None
    # A greedy incumbent remains a valid witness if the exact search exhausts
    # its state budget. Compare exact target cost, then smoothed leakage.
    def greedy(uncovered):
        selected = []
        while uncovered:
            possible = [m for m in choices if m & uncovered]
            def unit_cost(m):
                cost, tie, _ = rows[m][0]
                gain = (m & uncovered).bit_count()
                return cost / gain, tie / gain, -gain, m
            best = min(possible, key=unit_cost)
            selected.append(best)
            uncovered &= ~best
        return selected

    incumbent = greedy(universe)
    def score(selection):
        return (sum(rows[m][0][0] for m in selection), sum(rows[m][0][1] for m in selection),
                len(selection))
    visited = 0
    @lru_cache(None)
    def solve(uncovered):
        nonlocal visited
        visited += 1
        if not uncovered:
            return ()
        if visited > max_states:
            limits.add('max_states')
            return None
        bits = [i for i in range(uncovered.bit_length()) if uncovered & (1 << i)]
        pivot = min(bits, key=lambda i: sum(bool(m & (1 << i)) for m in choices))
        best = None
        for m in choices:
            if m & (1 << pivot):
                tail = solve(uncovered & ~m)
                if tail is not None:
                    path = (m, *tail)
                    if best is None or score(path) < score(best):
                        best = path
                if visited > max_states:
                    break
        return best
    if universe.bit_count() < 500 and max_states:
        optimum = solve(universe)
        if optimum is not None and score(optimum) < score(incumbent):
            incumbent = optimum
    else:
        limits.add('max_states' if not max_states else 'exact_search_cell_limit')
    return [rows[m][1:] for m in incumbent]
