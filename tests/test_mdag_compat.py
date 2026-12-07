"""Interoperability of indexed, named response tables with exact support queries."""
from itertools import product
import re

import numpy as np
import pytest
from pysat.solvers import NoSuchSolverError

from classical_supports.mdag_compat import SupportTester, one_off


def test_required_anchors_do_not_add_noise_to_a_deterministic_observed_child():
    parents = [(2,), (0,)]
    rows = [(1, 0), (1, 1)]
    assert SupportTester(parents, (2, 2), 2).feasibleQ_from_matrix(rows) is False
    st = SupportTester(parents, (2, 2), 1)
    assert st.potentially_feasibleQ_from_matrix_pair(rows[:1], rows)
    assert one_off(parents, [(7, 4), (7, 5)]) is False


def test_returned_named_ternary_table_replays_each_world():
    st = SupportTester(((2,), (0, 2)), (3, 3), 3)
    allowed = [(1, 2), (0, 0), (1, 0)]
    ok, names = st.feasibleQ_from_matrix(allowed, return_model=True)
    assert ok
    positive = set(names)
    def response(v, par):
        return next(y for y in range(3) if f"v[{v}]_{par}=={y}" in positive)

    def event(root):
        x = response(0, (root,))
        return x, response(1, (x, root))

    assert [event(root) for root in range(3)] == allowed
    with pytest.raises(NoSuchSolverError):
        st.feasibleQ_from_matrix(allowed, name="solver-does-not-exist")


@pytest.mark.parametrize("solver", ["g4", "kissat404"])
def test_named_core_reports_joint_events_from_distinct_anchors(solver):
    st = SupportTester(((3, 4), (4, 5), (3, 5)), (2,) * 3, 3)
    forbidden_triangle = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    ok, (antecedent, *consequents) = st.feasibleQ_from_matrix(forbidden_triangle, True, name=solver)
    assert not ok
    def event(factor):
        return tuple(map(int, re.findall(r"==([0-9]+)", factor)))

    assert {event(f) for f in re.findall(r"P\(([^)]*)\)", antecedent)} == set(forbidden_triangle)
    assert {event(f) for f in consequents} <= set(product(range(2), repeat=3)) - set(forbidden_triangle)
    assert all(f.endswith("=0") for f in consequents)


def test_multiword_support_ids_and_256_level_digits():
    st = SupportTester(((1,),), (256,), 11)
    assert st.from_list_to_matrix(np.array([1, 255], dtype=np.uint8)).tolist() == [[1], [255]]
    data = np.array([0, 2**82 + 3], dtype=object)
    assert st.from_list_to_integer(st.from_integer_to_list(data)).tolist() == data.tolist()

    # A tiny support ID may itself be written in a radix larger than uint64.
    wide = SupportTester(((65,),) * 65, (2,) * 65, 2)
    assert wide.from_integer_to_list(np.uint64(42)).tolist() == [0, 42]
