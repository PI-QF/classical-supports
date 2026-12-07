import json
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

import pytest

from classical_supports.enumeration import (
    EnumerationLimit, SupportCatalogue, classify_supports, graph_automorphisms, separation_relations,
)
from classical_supports.model import Case


def graph(name):
    path = Path(__file__).resolve().parents[1] / 'examples' / (name + '.json')
    return Case.from_dict(json.loads(path.read_text()))


def test_triangle_all_twenty_one_classes_and_full_support():
    case = graph('triangle-w')
    totals = Counter(status for k in range(1, 9) for _, status, _ in classify_supports(case, k))
    assert totals == {'compatible': 17, 'incompatible': 4}
    assert separation_relations(case) == ()
    assert len(tuple(graph_automorphisms(case))) == 6
    assert list(classify_supports(case, 3, beyond='esep')) == [
        (10, 'compatible', 'decision'), (14, 'incompatible', 'decision'), (29, 'incompatible', 'decision')]
    assert not list(classify_supports(case, 9))


def test_deletions_differ_from_conditional_independence_and_from_decision():
    case = graph('instrumental')
    assert separation_relations(case) == (((0, 2), (), (1,)),)
    assert separation_relations(case, include_deletions=False) == ()
    assert tuple(graph_automorphisms(case)) == ((0, 1, 2),)
    rows = dict((number, (status, why)) for number, status, why in classify_supports(case, 3))
    assert rows[12] == ('incompatible', 'esep')
    assert rows[21] == rows[29] == ('incompatible', 'decision')
    assert [n for n, s, _ in classify_supports(case, 3, beyond='dsep') if s == 'incompatible'] == [12, 21, 29]
    assert [n for n, s, _ in classify_supports(case, 3, beyond='esep') if s == 'incompatible'] == [21, 29]
    assert len(list(classify_supports(case, 3, symmetry='none'))) == 56


def test_native_restrictions_and_budgets():
    case = graph('independent-bits')
    assert separation_relations(case) == (((0, 1), (), ()),)
    assert list(classify_supports(case, 2, beyond='dsep')) == [(1, 'compatible', 'decision')]
    # Constant first column breaks the party swap and admits the horizontal line.
    restricted = dict(pp_relations=((0, ()),))
    assert list(classify_supports(case, 2, **restricted)) == [(1, 'compatible', 'decision')]
    assert list(classify_supports(case, 2, pp_relations=((1, ()),))) == [(2, 'compatible', 'decision')]
    for args in ({'max_candidates': 0}, {'max_permutations': 0}, {'max_separation_checks': 0}):
        with pytest.raises(EnumerationLimit):
            list(classify_supports(case, 2, **args))
    with pytest.raises(ValueError, match='graph separation'):
        list(classify_supports(graph('triangle-w'), 2, esep_relations=(((0, 1), (), ()),)))
    with pytest.raises(ValueError, match='subgroup'):
        list(classify_supports(graph('instrumental'), 2, visible_automorphisms=[(2, 1, 0)]))
    with pytest.raises(EnumerationLimit, match='support has 4 events'):
        list(classify_supports(case, 4, max_events_per_support=3))
    assert list(classify_supports(case, 10**10)) == []
    with pytest.raises(EnumerationLimit, match='support has'):
        list(SupportCatalogue((10**9,), 10**9).candidates())
    assert any(status == 'unknown' for _, status, _ in classify_supports(graph('triangle-w'), 3, max_entries=0))


def test_mixed_outcome_orbits_against_direct_label_permutations():
    cat = SupportCatalogue((2, 3, 2), 3, visible_automorphisms=[(0, 1, 2), (2, 1, 0)])
    rows = list(product(*(range(c) for c in cat.cards)))
    number = {row: i for i, row in enumerate(rows)}
    outcome_maps = [tuple(number[tuple(p[v] for p, v in zip(group, row))] for row in rows)
                    for group in product(*(permutations(range(c)) for c in cat.cards))]
    leasts = set()
    for labels in combinations(range(len(rows)), 3):
        code = cat.support_id(labels)
        expected = min(tuple(sorted(action[x] for x in labels)) for action in outcome_maps)
        assert cat.labels(cat.canonical_outcomes(code)) == expected
        leasts.add(cat.canonical(code))
    assert list(cat.candidates()) == sorted(leasts)
    assert len(leasts) == 9


def test_large_alphabets_only_use_first_k_values_for_representatives():
    cat = SupportCatalogue((10**9, 10**9), 2)
    assert [cat.labels(n) for n in cat.candidates(max_candidates=3)] == [
        (0, 1), (0, 10**9), (0, 10**9 + 1)]
    rows = [(10**9 - 1, 17), (10**9 - 2, 33)]
    n = cat.support_id([cat.event_id(row) for row in rows])
    assert n > 2**64
    assert tuple(cat.event(label) for label in cat.labels(cat.canonical_outcomes(n))) == ((0, 0), (1, 1))


def test_coherent_action_preserves_multiplicities_and_common_permutation():
    cat = SupportCatalogue((2, 2, 2), 2)
    signature = (1, 1, 4, 6)
    expected = min(tuple(sorted(cat.canonical_outcomes(cat.party_image(i, p)) for i in signature))
                   for p in permutations(range(3)))
    assert cat.coherent(signature[::-1]) == expected
    assert cat.coherent(signature) != tuple(sorted(min(cat.external_orbit(i)) for i in signature))


def test_sparse_mixed_fallback_against_all_row_orders():
    cat = SupportCatalogue((100, 100, 2), 4)
    rows = [(37, 19, 1), (37, 78, 0), (22, 23, 1), (22, 19, 0)]
    def first_appearance(ordered):
        maps = [{} for _ in cat.cards]
        return tuple(tuple(m.setdefault(v, len(m)) for m, v in zip(maps, row)) for row in ordered)
    expected = min(first_appearance(ordered) for ordered in permutations(rows))
    actual = cat.canonical_outcomes(cat.support_id(cat.event_id(row) for row in rows))
    assert tuple(cat.event(x) for x in cat.labels(actual)) == expected
    # A single support orbit at k=1000 fits a one-candidate budget.
    single = SupportCatalogue((1001,), 1000)
    assert list(single.candidates(max_candidates=1)) == [single.support_id(range(1000))]


def test_explicit_empty_separation_set_and_identity_need_no_group_enumeration():
    case = Case.from_graph([f'X{i}' for i in range(18)], cardinalities=[2]*18, events=[[0]*18])
    identity = tuple(range(18))
    assert list(classify_supports(case, 1, esep_relations=(), visible_automorphisms=[identity],
                                  max_separation_checks=0, max_permutations=1)) == [(0, 'compatible', 'decision')]


def test_named_graph_with_cardinalities_needs_no_input_support():
    from classical_supports import classify_graph_supports
    result = classify_graph_supports(('X', 'A', 'B'), 3, cardinalities=(2, 3, 2),
                                     arrows=[('X', 'A'), ('A', 'B')], sources={'U': ('A', 'B')},
                                     beyond='esep')
    assert [number for number, status, _ in result if status == 'incompatible'] == [31, 43]
