"""Automatic projected cover discovery and independent proof replay."""
from copy import deepcopy
from fractions import Fraction as F
import json
from pathlib import Path

import pytest

from classical_supports.witness.layout import Layout
from classical_supports import discover_witness, verify
from classical_supports.model import Case
from classical_supports.probability import evaluate_inequality, noisy_support

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'


def load(name):
    return Case.from_json((EXAMPLES / (name + '.json')).read_text())


def test_rediscover_spiral_without_root_or_premises():
    case = load('triangle-w')
    pure = discover_witness(case)
    noisy = discover_witness(case, target=noisy_support(case, '1/10'))
    assert pure['inequality'] == noisy['inequality']
    assert pure['gap'] == '1/27' and noisy['gap'] == '33/8000'
    assert verify(case, json.loads(json.dumps(noisy)))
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
    receipt = discover_witness(case)
    assert receipt['status'] == 'witness'
    assert '"conflict"' in json.dumps(receipt['evidence']['proof'])
    assert verify(case, receipt)
    def break_conflict(tree):
        if 'conflict' in tree:
            tree['conflict'][1] = tree['conflict'][0]
            return True
        return any(break_conflict(c) for c in tree.get('children', []))
    assert break_conflict(receipt['evidence']['proof'])
    assert not verify(case, receipt)


def test_independent_sources_can_be_read_as_one_observed_joint():
    case = load('independent-bits')
    layout = Layout(case)
    event = ((layout.site(0, (0, 1)), 0), (layout.site(1, (0, 1)), 1))
    assert set(layout.interpretations(event)) == {(((0, 0), (1, 1)),), (((0, 0),), ((1, 1),))}
    receipt = discover_witness(case, search='best', target=noisy_support(case, '1/10'))
    assert receipt['gap'] == '9/40'
    assert verify(case, receipt)


def test_nonbinary_integer_outcomes_and_projection():
    c = Case.from_graph(["A", "B"], events=[(0, 0), (1, 1), (2, 2)])
    witness = discover_witness(c)
    assert verify(c, witness)
    assert witness['status'] == 'witness'


@pytest.mark.parametrize('field', ['gap', 'rhs', 'target', 'fingerprint', 'conclusions',
                                   'proof', 'inequality', 'antecedent', 'method'])
def test_reject_mutations(field):
    c = load('triangle-w')
    r = deepcopy(discover_witness(c))
    obj = r["evidence"] if field in ("conclusions", "proof", "antecedent") else r
    if field == 'conclusions':
        obj[field].pop()
    elif field == 'proof':
        obj[field]['children'].pop()
    elif field == 'antecedent':
        obj[field]['factors'] = [[[0, 1], [1, 1], [2, 1]]]
    elif field == 'inequality':
        obj[field]['lhs'][0][0] = '2'
    else:
        obj[field] = 'bad'
    assert not verify(c, r)


def test_honest_budgets_and_compatible_support():
    c = load('triangle-w')
    receipt = discover_witness(c, max_assignments=0)
    assert receipt['status'] == 'unknown' and 'max_assignments' in receipt['search']['limits_reached']
    receipt = discover_witness(c, max_layouts=0)
    assert receipt['status'] == 'unknown' and 'max_layouts' in receipt['search']['limits_reached']
    assert discover_witness(load('triangle-w-vacuum'))['status'] == 'unknown'
    assert not verify(c, receipt)
    with pytest.raises(ValueError):
        discover_witness(c, target=[F(1, 3)])
