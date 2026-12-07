"""Regression signatures from mDAG-analysis 361c9f9, including mixed cards."""
import pytest

np = pytest.importorskip("numpy")
from classical_supports.mdag_catalogue import CumulativeSupportTesting, SmartSupportTesting, SupportTesting


def test_mixed_instrumental_signature_and_separation_subsets():
    test = SmartSupportTesting(((3,), (0, 4), (1, 4)), (2, 3, 2), 3, (((0, 2), (), (1,)),))
    assert test.unique_candidate_supports_as_compressed_integers.tolist() == [14, 18, 20, 28, 29, 30, 31, 34, 35, 42, 43, 46]
    assert test.infeasible_supports_due_to_esep_as_compressed_integers.tolist() == [18]
    assert test.unique_infeasible_supports_beyond_dsep_as_compressed_integers().tolist() == [18, 31, 43]
    assert test.unique_infeasible_supports_beyond_esep_as_expanded_integers().tolist() == [31, 43]
    assert test.unique_infeasible_supports_as_integers_unlabelled().tolist() == [18, 31, 43]
    assert test.interesting_due_to_esep


def test_full_support_cutoff_and_fixed_size_radix_signatures():
    args = ((2,), (3,)), (2, 2)
    assert SupportTesting(*args, 4).unique_candidate_supports_as_compressed_lists.shape == (0, 0)
    group = ((0, 1), (1, 0))
    test = CumulativeSupportTesting(*args, 3, visible_automorphisms=group)
    assert test.all_infeasible_supports_unlabelled.tolist() == [3, 6]
    m = test.from_integer_to_matrix([3, 6])
    assert m.shape == (2, 3, 2)
    assert test.from_matrix_to_integer(supports_as_matrices=m).tolist() == [3, 6]


def test_perfect_prediction_and_subclass_query_dispatch():
    class Tagged(SupportTesting):
        def feasibleQ_from_integer(self, i, *, marker):
            assert marker == "model"
            return False, ['test core']
    test = Tagged(((2,), (3,)), (2, 2), 2, pp_relations=((0, (1,)),))
    assert test.unique_candidate_supports_as_compressed_integers.tolist() == [1, 3]
    assert test.unique_infeasible_supports_as_compressed_integers(marker="model").tolist() == [1, 3]
