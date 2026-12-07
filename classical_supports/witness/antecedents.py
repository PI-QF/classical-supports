"""Choose supported anchors and relax them to independent observed marginals."""

from itertools import combinations, islice, product, zip_longest

from ..decision import _requirements


def select_anchors(case, events):
    if events is None:
        return case.events
    if type(events) not in (list, tuple) or not events:
        raise ValueError("anchors must be a nonempty list of full support outcomes")
    anchors = _requirements(case, events)
    if len(anchors) != len(events):
        raise ValueError("anchors must be distinct full support outcomes")
    return anchors


def relaxed_roots(layout, max_anchors, max_root_literals, max_roots, max_proposals, limits, anchors=None, fixed=False):
    """Yield supported marginal products by erasing anchor literals."""
    case = layout.case
    nodes = range(len(case.cards))
    events = case.events if anchors is None else anchors
    max_anchors = min(max_anchors, max_root_literals, len(events))
    frequency = [{v: 0 for v in range(case.cards[n])} for n in nodes]
    for event in case.events:
        for n in nodes:
            frequency[n][event[n]] += 1
    # Give every anchor count a share before spending the bound on projections.
    proposals = 0
    if fixed and len(events) > max_anchors:
        return
    widths = (len(events),) if fixed else range(max_anchors, 0, -1)
    for width in widths:
        visited = set()
        quota = max(1, (max_roots + max_anchors - 1) // max_anchors)
        for literals in range(width, min(max_root_literals, width*len(nodes)) + 1):
            for group in combinations(events, width):
                choices = []
                for anchor in group:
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
                    for draw, (anchor, selection) in enumerate(zip(group, projections)):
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


def antecedents(layout, anchors, relax, limits, reached, *, fixed=False):
    """Search relaxations and intact diagonal events within the same root budget."""
    args = [limits[k] for k in ("max_anchors", "max_root_literals", "max_roots", "max_proposals")]
    if fixed and len(anchors) > limits["max_anchors"]:
        reached.add("max_anchors")
        return
    relaxed = relaxed_roots(layout, *args, reached, anchors=anchors, fixed=fixed) if relax else ()
    def intact():
        widths = (len(anchors),) if fixed else range(min(limits["max_anchors"], len(anchors)), 0, -1)
        for width in widths:
            for group in combinations(anchors, width):
                factors = tuple(tuple(enumerate(event)) for event in group)
                root = tuple(sorted((layout.site(v, (i,) * len(layout.case.sources)), a)
                                    for i, factor in enumerate(factors) for v, a in factor))
                yield root, tuple(sorted(factors))
    seen = set()
    for pair in zip_longest(relaxed, intact()):
        for candidate in pair:
            if candidate is not None and candidate not in seen:
                seen.add(candidate)
                yield candidate
