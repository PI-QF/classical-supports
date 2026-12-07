"""Automatic projected cover discovery and independent proof replay."""
from copy import deepcopy
from fractions import Fraction as F
import json
from pathlib import Path

import pytest

from classical_supports._cover_ir import Layout
from classical_supports.covers import discover_cover, verify_cover
from classical_supports.model import Case
from classical_supports.probability import evaluate_inequality, noisy_support

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'


def load(name):
    return Case.from_json((EXAMPLES / (name + '.json')).read_text())


def test_rediscover_spiral_without_root_or_premises():
    case = load('triangle-w')
    pure = discover_cover(case)
    noisy = discover_cover(case, target=noisy_support(case, '1/10'))
    assert pure['inequality'] == noisy['inequality']
    assert pure['gap'] == '1/27' and noisy['gap'] == '33/8000'
    assert verify_cover(case, json.loads(json.dumps(noisy)))
    one = lambda n: [[n, 1]]
    eq43 = {
        'lhs': [['1', [one(0), one(1), one(2)]]],
        'rhs': [['1', [[[0, 0], [1, 0], [2, 0]]]],
                ['1', [one(0), [[1, 1], [2, 1]]]],
                ['1', [[[0, 1], [1, 1]], one(2)]],
                ['1', [[[0, 1], [2, 1]], one(1)]]],
    }
    assert noisy['inequality'] == eq43
    for e, positive in [(F(11213548, 10**8), True), (F(11213549, 10**8), False)]:
        _, _, gap = evaluate_inequality(case, eq43, noisy_support(case, e))
        assert gap == (e**3 - 21*e**2 - 69*e + 8) / 216
        assert (gap > 0) == positive


def test_directed_consistency_needed_in_instrumental():
    case = load('instrumental')
    receipt = discover_cover(case)
    assert receipt['status'] == 'witness'
    assert '"conflict"' in json.dumps(receipt['proof'])
    assert verify_cover(case, receipt)
    def break_conflict(tree):
        if 'conflict' in tree:
            tree['conflict'][1] = tree['conflict'][0]
            return True
        return any(break_conflict(c) for c in tree.get('children', []))
    assert break_conflict(receipt['proof'])
    assert not verify_cover(case, receipt)


def test_independent_sources_can_be_read_as_one_observed_joint():
    case = load('independent-bits')
    layout = Layout(case)
    event = ((layout.site(0, (0, 1)), 0), (layout.site(1, (0, 1)), 1))
    assert set(layout.interpretations(event)) == {(((0, 0), (1, 1)),), (((0, 0),), ((1, 1),))}
    receipt = discover_cover(case, search='best', target=noisy_support(case, '1/10'))
    assert receipt['gap'] == '9/40'
    assert verify_cover(case, receipt)


def test_nonbinary_old_names_and_projection():
    d = load('independent-bits').to_dict()
    names = ['red', 'ivory', 'blue']
    for vertex in d['graph']['observed']:
        vertex['outcomes'] = names
    d['support']['events'] = [[name, name] for name in names]
    c = Case.from_dict(d)
    witness = discover_cover(c)
    assert verify_cover(c, witness)
    assert witness['status'] == 'witness'


@pytest.mark.parametrize('field', ['gap', 'rhs', 'target', 'case_fingerprint', 'conclusions',
                                   'proof', 'inequality', 'antecedent', 'scope'])
def test_reject_mutations(field):
    c = load('triangle-w')
    r = deepcopy(discover_cover(c))
    if field == 'conclusions':
        r[field].pop()
    elif field == 'proof':
        r[field]['children'].pop()
    elif field == 'antecedent':
        r[field]['factors'] = [[[0, 1], [1, 1], [2, 1]]]
    elif field == 'inequality':
        r[field]['lhs'][0][0] = '2'
    else:
        r[field] = 'bad'
    assert not verify_cover(c, r)


def test_honest_budgets_and_compatible_support():
    c = load('triangle-w')
    receipt = discover_cover(c, max_assignments=0)
    assert receipt['status'] == 'unknown' and 'max_assignments' in receipt['search']['limits_reached']
    receipt = discover_cover(c, max_layouts=0)
    assert receipt['status'] == 'unknown' and 'max_layouts' in receipt['search']['limits_reached']
    assert discover_cover(load('triangle-w-vacuum'))['status'] == 'unknown'
    assert not verify_cover(c, receipt)
    with pytest.raises(ValueError):
        discover_cover(c, target=[F(1, 3)])
