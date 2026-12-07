"""Check discovery proposals against directed tables and the square-361 optimum."""
from itertools import product
from time import monotonic

import numpy as np
import pytest

from classical_supports import Case
from classical_supports.witness._guarantee_search import ResponseSearch
from classical_supports.decision import _Limit
from classical_supports.witness.guarantee import _Tables, _LIMITS, fit_guarantee, verify_guarantee


def test_mixed_radix_search_matches_independent_directed_table_counts():
    case = Case.from_graph(('X', 'A', 'B'), arrows=(('X', 'A'), ('A', 'B')),
                           sources={'U': ('A', 'B')}, cardinalities=(2, 2, 3),
                           events=[(0, 0, 0), (1, 0, 2)])
    model = _Tables(case, case.events, {k: v[0] for k, v in _LIMITS.items()}, None, enumerate_all=False)
    search = ResponseSearch.build(model, 200_000, None, np)
    assert search is not None
    words = search._initial(20)
    neighbors = search._neighbors(words)
    weights = np.arange(len(model.rows), dtype=float)
    for word, neighborhood in zip(words, neighbors):
        code = search._table_id(word)
        assert list(map(search._table_id, neighborhood)) == list(model.neighbors(code))[::-1]
        costs = search._scores(neighborhood, weights[search.rows], None)
        assert costs.tolist() == [weights @ model.counts(search._table_id(w)) for w in neighborhood]
    assert ResponseSearch.build(model, 1, None, np) is None
    with pytest.raises(_Limit):
        search.underpriced(weights, 1, monotonic()-1)


def test_conditioned_square_361_exact_saddle_point():
    # Restivo–Brunner–Rosset's binary square, with the three conditioned anchors.
    forbidden = {(0, 0, 0, 0), (0, 1, 0, 1), (1, 0, 1, 0), (1, 1, 1, 1)}
    case = Case.from_graph(
        ('A', 'B', 'C', 'D'), cardinalities=(2, 2, 2, 2),
        sources={'AB': ('A', 'B'), 'BC': ('B', 'C'), 'CD': ('C', 'D'), 'AD': ('A', 'D')},
        events=[e for e in product(range(2), repeat=4) if e not in forbidden],
    )
    anchors = [(0, 0, 0, 1), (0, 0, 1, 0), (1, 1, 0, 0)]
    receipt = fit_guarantee(case, anchors=anchors, backend='sat')
    assert receipt['evidence']['rho'] == '25/1356' and receipt['evidence']['optimal']
    assert verify_guarantee(case, receipt)
