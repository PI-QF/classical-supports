"""Unit charges with an explicit exhaustive case-split proof."""

import json
from collections import Counter
from fractions import Fraction
from functools import lru_cache

from .layout import Layout, decode_event, encode_event, encode_site, factor_json, factor_tuple
from .layout import conflict
from ..decision import _Limit, _tick
from ..probability import evaluate_inequality, rational, term_evaluator


def _row(row):
    return {"event": encode_event(row.event), "factors": factor_json(row.term),
            "blocks": [[encode_site(site) for site in group] for group in row.blocks]}


def _inequality(lhs, rows):
    counts = Counter(term for _, term in rows)
    return {'lhs': [['1', factor_json(lhs)]],
            'rhs': [[str(count), factor_json(term)] for term, count in sorted(counts.items())]}


def _tree(layout, sites, fixed, rows, deadline):
    _tick(deadline)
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
        children.append(_tree(layout, sites, fixed, rows, deadline))
    del fixed[site]
    return {'site': encode_site(site), 'variable': layout.case.variables[site[0]],
            'draws': [[layout.case.sources[i], j] for i, j in sorted(layout.draws(site))],
            'outcomes': list(range(layout.case.cards[site[0]])), 'children': children}


def fit_tree(problem, masses, limits, reached, deadline=None):
    """Find a unit cover, then backtrack over the selected conclusions to explain it."""
    cells = tuple(problem.cells())
    universe = (1 << len(cells)) - 1
    hits = {}
    for i, values in enumerate(cells):
        _tick(deadline)
        for pos, value in enumerate(values):
            key = pos, value
            hits[key] = hits.get(key, 0) | (1 << i)

    price = term_evaluator(problem.case, masses)
    uniform = Fraction(1, len(masses))
    smooth = term_evaluator(problem.case, tuple((9*p + uniform)/10 for p in masses))
    choices = {}
    for row in problem.rows:
        _tick(deadline)
        mask = universe
        for literal in row.images[0]:
            mask &= hits.get(literal, 0)
        if mask:
            score = price(row.term), smooth(row.term), len(row.event)
            if mask not in choices or score < choices[mask][0]:
                choices[mask] = score, row
    selection = minimum_cover(choices, universe, limits["max_states"], reached, deadline) if cells else []
    if selection is None:
        return None
    chosen = [row for row, in selection]
    rows = [(row.event, row.term) for row in chosen]
    left = price(problem.root.term)
    right = sum((price(row.term) for row in chosen), Fraction())
    if left <= right:
        return None
    return {"inequality": _inequality(problem.root.term, rows), "target": list(map(str, masses)),
            "lhs": str(left), "rhs": str(right), "gap": str(left-right),
            "evidence": {"antecedent": _row(problem.root), "conclusions": [_row(row) for row in chosen],
                         "sites": [encode_site(s) for s in problem.sites],
                         "proof": _tree(problem.layout, problem.sites, dict(problem.root.event), rows, deadline)}}


def verify_tree(case, certificate, *, deadline=None):
    """Independently check physical factors, signs, costs and every branch."""
    try:
        return _verify(case, certificate, deadline)
    except (_Limit, TypeError, ValueError, KeyError, IndexError, ZeroDivisionError, RecursionError):
        return False


def _verify(case, c, deadline):
    _tick(deadline)
    evidence = c["evidence"]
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
    root, lhs = read_row(evidence['antecedent'])
    rows = [read_row(r) for r in evidence['conclusions']]
    if json.dumps(c.get('inequality'), sort_keys=True) != json.dumps(_inequality(lhs, rows), sort_keys=True):
        return False
    def supported(factor):
        return any(all(x[n] == v for n, v in factor) for x in case.events)
    if not all(supported(f) for f in lhs) or any(all(supported(f) for f in t) for _, t in rows):
        return False
    sites = tuple(site_from_json(obj) for obj in evidence['sites'])
    if sites != layout.closure(sites) or not all(s in sites for e in [root, *(v for v, _ in rows)] for s, _ in e):
        return False
    left, right, _ = evaluate_inequality(case, c['inequality'], c['target'])
    if (left <= right or (rational(c['lhs']), rational(c['rhs']), rational(c['gap']))
            != (left, right, left - right)):
        return False
    def replay(proof, path):
        _tick(deadline)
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
                or json.dumps(proof['outcomes']) != json.dumps(list(range(case.cards[s[0]])))
                or not isinstance(children, list) or len(children) != case.cards[s[0]]):
            return False
        for value, child in enumerate(children):
            path[s] = value
            ok = replay(child, path)
            del path[s]
            if not ok:
                return False
        return True
    return replay(evidence['proof'], dict(root))


def minimum_cover(rows, universe, max_states, limits, deadline=None):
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
            _tick(deadline)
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
        _tick(deadline)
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
