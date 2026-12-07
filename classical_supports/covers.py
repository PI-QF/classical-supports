"""Discover classical marginal-product inequalities from projected Fraser worlds."""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod

from ._cover_ir import Layout, decode_event, encode_event, encode_site, factor_json, factor_tuple
from ._cover_search import conflict, covers_on, layouts, roots
from .probability import distribution, evaluate_inequality, noisy_support, rational

KIND = 'branch-cover'
SCOPE = 'Verified integral cover for the displayed antecedent and placements. No optimality claim.'


def _law(case, target):
    outcomes = tuple(product(*(range(c) for c in case.cards)))
    masses = noisy_support(case, 0) if target is None else distribution(case, target)
    return outcomes, masses


def _evaluator(outcomes, masses):
    @lru_cache(None)
    def marginal(factor):
        return sum(p for x, p in zip(outcomes, masses) if all(x[n] == v for n, v in factor))
    @lru_cache(None)
    def evaluate(term):
        return prod((marginal(f) for f in term), start=Fraction(1))
    return evaluate


def _row(event, term, groups):
    return {'event': encode_event(event), 'factors': factor_json(term),
            'blocks': [[encode_site(s) for s, _ in group] for group in groups]}


def _root_row(root, term):
    # The antecedent came from independent diagonal runs; all labels on
    # each site have that run's index. Preserve this known placement directly.
    groups = defaultdict(list)
    for site, value in root:
        groups[site[1][0]].append((site, value))
    return _row(root, term, groups.values())


def _inequality(lhs, rows):
    counts = Counter(term for _, term in rows)
    return {'lhs': [['1', factor_json(lhs)]],
            'rhs': [[str(count), factor_json(term)] for term, count in sorted(counts.items())]}


def _tree(layout, sites, fixed, rows):
    for i, (event, _) in enumerate(rows):
        if all(fixed.get(s) == v for s, v in event):
            return {'covered': i}
    pair = conflict(layout, fixed)
    if pair:
        return {'conflict': [encode_site(s) for s in pair]}
    # Branch first on a site that exposes a charged cylinder; the ancestry
    # order breaks ties and eventually decides every available response.
    open_rows = [event for event, _ in rows if all(s not in fixed or fixed[s] == v for s, v in event)]
    free = [s for s in sites if s not in fixed]
    site = max(free, key=lambda s: sum(any(t == s for t, _ in e) for e in open_rows))
    children = []
    for v in range(layout.case.cards[site[0]]):
        fixed[site] = v
        children.append(_tree(layout, sites, fixed, rows))
    del fixed[site]
    return {'site': encode_site(site), 'variable': layout.case.variables[site[0]],
            'draws': [[layout.case.sources[i], j] for i, j in sorted(layout.draws(site))],
            'outcomes': list(range(layout.case.cards[site[0]])), 'children': children}


def discover_cover(case, *, target=None, search='first', max_anchors=3, max_root_literals=3, max_roots=90,
                   max_layout_sites=9, max_worlds=32, max_layouts=180, max_assignments=512,
                   max_cylinder=4, max_candidates=3000, max_states=200, max_outcomes=65536, max_proposals=10000, max_interpretations=6000):
    """Return a replayable inequality or a budget-scoped unknown.

    The target is a dense list of probabilities in lexicographic encoded-outcome
    order. Default: uniform on the observed support. See docs/covers.md.
    """
    options = {k: v for k, v in locals().copy().items() if k.startswith('max_')}
    if any(type(v) is not int or v < 0 for v in options.values()):
        raise ValueError('search limits must be nonnegative integers')
    if search not in ('first', 'best'):
        raise ValueError("search must be 'first' or 'best'")
    base = {'kind': KIND, 'version': 1, 'case_fingerprint': case.fingerprint}
    if prod(case.cards) > max_outcomes:
        return {**base, 'status': 'unknown', 'reason': 'max_outcomes',
                'search': {'strategy': search, 'roots_tried': 0, 'layouts_tried': 0,
                           'limits': options, 'limits_reached': ['max_outcomes']}}
    outcomes, masses = _law(case, target)
    probability = _evaluator(outcomes, masses)
    uniform = Fraction(1, len(masses))
    smoothed = _evaluator(outcomes, tuple((9*p + uniform)/10 for p in masses))
    @lru_cache(None)
    def supported(f):
        return any(all(x[n] == v for n, v in f) for x in case.events)
    layout = Layout(case)
    scanned = root_count = 0
    limits = set()
    incumbent = None
    best_gap = Fraction()
    def finish(result):
        return {**result, 'search': {'strategy': search, 'roots_tried': root_count,
                                     'layouts_tried': scanned, 'limits': options,
                                     'limits_reached': sorted(limits)}}
    if not max_anchors or not max_root_literals or not max_roots:
        limits.update(k for k in ('max_anchors', 'max_root_literals', 'max_roots') if not options[k])
        return finish({**base, 'status': 'unknown', 'reason': 'antecedent budget is zero'})
    for root, lhs in roots(layout, max_anchors, max_root_literals, max_roots, max_proposals, limits):
        if root_count >= max_roots or scanned >= max_layouts:
            limits.add('max_roots' if root_count >= max_roots else 'max_layouts')
            break
        root_count += 1
        left = probability(lhs)
        if not left:
            continue
        for sites in layouts(layout, root, max_worlds, max_layout_sites, limits):
            if scanned >= max_layouts:
                limits.add('max_layouts')
                break
            scanned += 1
            placed = covers_on(layout, sites, root, probability, smoothed, supported, options, limits)
            if placed is None:
                continue
            rows = [(event, term) for event, term, _ in placed]
            right = sum((probability(r) for _, r in rows), Fraction())
            if left-right <= best_gap:
                continue
            cert = {**base, 'status': 'witness', 'scope': SCOPE,
                    'target': list(map(str, masses)), 'antecedent': _root_row(root, lhs),
                    'inequality': _inequality(lhs, rows),
                    'conclusions': [_row(*row) for row in placed],
                    'sites': [encode_site(s) for s in sites],
                    'lhs': str(left), 'rhs': str(right), 'gap': str(left-right),
                    'proof': _tree(layout, sites, dict(root), rows)}
            if not verify_cover(case, cert):
                raise RuntimeError('internal branch-cover replay failed')
            incumbent, best_gap = cert, left-right
            if search == 'first':
                return finish(incumbent)
    if incumbent is not None:
        return finish(incumbent)
    return finish({**base, 'status': 'unknown', 'reason': 'no strict cover in the searched budget'})


def verify_cover(case, certificate):
    """Independently check physical factors, signs, costs and every branch."""
    try:
        return _verify(case, certificate)
    except (TypeError, ValueError, KeyError, IndexError, ZeroDivisionError, RecursionError):
        return False


def _verify(case, c):
    if (not isinstance(c, dict) or c.get('kind') != KIND or type(c.get('version')) is not int
            or c['version'] != 1 or c.get('status') != 'witness'
            or not case.matches_fingerprint(c.get('case_fingerprint')) or c.get('scope') != SCOPE):
        return False
    layout = Layout(case)
    def site_from_json(obj):
        n, labels = obj
        s = n, tuple(labels)
        if not isinstance(obj, list) or not isinstance(labels, list) or not layout.valid_site(s):
            raise ValueError('invalid site')
        return s
    def read_row(row):
        event = decode_event(row['event'])
        for n, idx, value in row['event']:
            site_from_json([n, idx])
            if type(value) is not int or not 0 <= value < case.cards[n]:
                raise ValueError('invalid outcome')
        if not event or tuple(sorted(event)) != event or len(dict(event)) != len(event):
            raise ValueError('duplicate or unordered site')
        term = factor_tuple(row['factors'])
        if any(type(i) is not int for f in term for pair in f for i in pair):
            raise ValueError('invalid factor index')
        # Check the named partition itself, independently of factor discovery.
        groups = [tuple(site_from_json(obj) for obj in g) for g in row['blocks']]
        if any(not g for g in groups):
            raise ValueError('empty factor')
        if sorted(s for group in groups for s in group) != sorted(dict(event)):
            raise ValueError('blocks must partition all sites exactly once')
        used_draws = set()
        physical = []
        values = dict(event)
        for group in groups:
            draws = set().union(*(layout.draws(s) for s in group))
            if (len({s[0] for s in group}) != len(group) or len(dict(draws)) != len(draws)
                    or used_draws & draws):
                raise ValueError('blocks must be injectable and use disjoint source draws')
            used_draws.update(draws)
            physical.append(tuple(sorted((s[0], values[s]) for s in group)))
        if term != tuple(sorted(physical)):
            raise ValueError('reported factors differ from their named sites')
        return event, term
    root, lhs = read_row(c['antecedent'])
    rows = [read_row(r) for r in c['conclusions']]
    if json.dumps(c.get('inequality'), sort_keys=True) != json.dumps(_inequality(lhs, rows), sort_keys=True):
        return False
    def supported(factor):
        return any(all(x[n] == v for n, v in factor) for x in case.events)
    if not all(supported(f) for f in lhs) or any(all(supported(f) for f in t) for _, t in rows):
        return False
    sites = tuple(site_from_json(obj) for obj in c['sites'])
    if sites != layout.closure(sites) or not all(s in sites for e in [root, *(v for v, _ in rows)] for s, _ in e):
        return False
    left, right, _ = evaluate_inequality(case, c['inequality'], c['target'])
    if (left <= right or (rational(c['lhs']), rational(c['rhs']), rational(c['gap']))
            != (left, right, left - right)):
        return False
    def replay(proof, path):
        if not isinstance(proof, dict):
            return False
        if set(proof) == {'covered'}:
            i = proof['covered']
            return (type(i) is int and 0 <= i < len(rows)
                    and all(path.get(s) == v for s, v in rows[i][0]))
        if set(proof) == {'conflict'}:
            a, b = (site_from_json(obj) for obj in proof['conflict'])
            if a not in path or b not in path or a[0] != b[0] or path[a] == path[b]:
                return False
            node = a[0]
            if any(dict(layout.draws(a))[i] != dict(layout.draws(b))[i] for i in case.source_parents[node]):
                return False
            return all(p in path and q in path and path[p] == path[q]
                       for p, q in zip(layout.parent_sites(a), layout.parent_sites(b)))
        if set(proof) != {'site', 'variable', 'draws', 'outcomes', 'children'}:
            return False
        s = site_from_json(proof['site'])
        children = proof['children']
        if (s not in sites or s in path or proof['variable'] != case.variables[s[0]]
                or json.dumps(proof['draws']) != json.dumps([[case.sources[i], j] for i, j in sorted(layout.draws(s))])
                or json.dumps(proof['outcomes']) != json.dumps(list(case.outcomes_for_fingerprint(c['case_fingerprint'], s[0])))
                or not isinstance(children, list) or len(children) != case.cards[s[0]]):
            return False
        for value, child in enumerate(children):
            path[s] = value
            ok = replay(child, path)
            del path[s]
            if not ok:
                return False
        return True
    return replay(c['proof'], dict(root))
