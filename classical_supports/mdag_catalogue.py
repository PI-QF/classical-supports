"""NumPy-facing catalogue adapters for mDAG-analysis support-enumeration callers."""
from functools import cached_property, wraps
from itertools import permutations, product

import numpy as np

from .enumeration import (
    SupportCatalogue, does_this_dsep_rule_out_this_support, does_this_esep_rule_out_this_support,
    product_support_test, satisfies_perfect_predictions,
)
from .mdag_compat import SupportTester, verdict


def explore_candidates(candidates, verbose=False, message=''):
    if verbose:
        try:
            import progressbar
        except ImportError:
            return candidates
        return progressbar.progressbar(candidates, prefix=message)
    return candidates


def generate_supports_satisfying_pp_restriction(i, pp_vector, candidate_support_matrices, **kwargs):
    for s in explore_candidates(candidate_support_matrices, **kwargs):
        if satisfies_perfect_predictions(s, [(i, pp_vector)]):
            yield s


def extract_support_matrices_satisfying_pprestrictions(self, candidate_support_matrices_raw, pp_restrictions,
                                                       verbose=True):
    if not pp_restrictions:
        return candidate_support_matrices_raw
    found = candidate_support_matrices_raw
    for i, predictors in pp_restrictions:
        found = np.asarray(list(self.generate_supports_satisfying_pp_restriction(
            i, predictors, found, verbose=verbose)), dtype=self.matrix_dtype)
    return found


def _answers(fn):
    """Cache per tester and preserve caller-supplied solver options."""
    @wraps(fn)
    def run(self, **kwargs):
        key = (fn.__name__, tuple(sorted(kwargs.items())))
        try:
            hash(key)
        except TypeError:
            return fn(self, **kwargs)
        if key not in self._answers:
            self._answers[key] = fn(self, **kwargs)
        return self._answers[key]
    return run


class SupportTesting(SupportTester):
    def __init__(self, *args, pp_relations=(), visible_automorphisms=(), **kwargs):
        super().__init__(*args, **kwargs)
        self.must_perfectpredict = pp_relations
        self.visible_automorphisms = visible_automorphisms
        self._answers = {}
        self._catalogue = SupportCatalogue(self.observed_cardinalities, self.nof_events,
                                           visible_automorphisms=visible_automorphisms)

    explore_candidates = staticmethod(explore_candidates)
    generate_supports_satisfying_pp_restriction = staticmethod(generate_supports_satisfying_pp_restriction)
    extract_support_matrices_satisfying_pprestrictions = extract_support_matrices_satisfying_pprestrictions

    @cached_property
    def outcome_relabelling_group(self):
        cat = self._catalogue
        if all(c == 2 for c in cat.cards):
            labels = np.arange(cat.volume, dtype=self.list_dtype)
            return np.bitwise_xor.outer(labels, labels)
        rows = [cat.event(i) for i in range(cat.volume)]
        return np.array([[cat.event_id(perm[v] for perm, v in zip(perms, row)) for row in rows]
                         for perms in product(*(permutations(range(c)) for c in cat.cards))], dtype=self.list_dtype)

    def canonical_under_outcome_relabelling(self, n):
        return self._catalogue.canonical_outcomes(n)

    def _group_table(self, orders):
        grid = np.arange(self._catalogue.volume, dtype=self.list_dtype).reshape(self._catalogue.cards)
        return np.array([grid.transpose(p).ravel() for p in orders], dtype=self.list_dtype)

    @cached_property
    def internal_party_relabelling_group(self):
        return self._group_table(self._catalogue.internal)

    @cached_property
    def has_internal_party_symmetry(self):
        return len(self._catalogue.internal) > 1

    @cached_property
    def visible_nonautomorphisms(self):
        return [p for p in permutations(self._catalogue.identity) if p not in self.visible_automorphisms]

    @cached_property
    def external_party_relabelling_group(self):
        return self._group_table(self._catalogue.external)

    def orbit_under_external_party_relabelling(self, n):
        return np.array(self._catalogue.external_orbit(n), dtype=self.int_dtype)

    def orbit_under_internal_party_relabelling(self, n):
        return np.array(self._catalogue.internal_orbit(n), dtype=self.int_dtype)

    def compress_integers_into_canonical_under_independent_relabelling(self, set_of_integers):
        if self.has_internal_party_symmetry:
            numbers = {self._catalogue.canonical(n) for n in set_of_integers}
        else:
            numbers = set_of_integers
        return np.array(sorted(numbers), dtype=self.int_dtype)

    def expand_integers_from_canonical_via_internal_party_relabelling(self, list_of_integers):
        if not self.has_internal_party_symmetry or not len(list_of_integers):
            return list_of_integers
        cat = self._catalogue
        values = {cat.canonical_outcomes(v) for n in list_of_integers for v in cat.internal_orbit(n)}
        return np.array(sorted(values), dtype=self.int_dtype)

    def convert_integers_into_canonical_under_coherent_relabelling(self, list_of_integers):
        return np.array(self._catalogue.coherent(list_of_integers), dtype=self.int_dtype)

    @cached_property
    def unique_candidate_supports_as_compressed_lists(self):
        cat = self._catalogue
        if cat.n == 0 or (cat.n >= cat.volume and cat.n != 1):
            return np.empty((0, 0), dtype=self.list_dtype)
        candidates = np.asarray([cat.labels(n) for n in cat.candidates(include_full=False, max_events_per_support=None)],
                                dtype=self.list_dtype)
        if self.must_perfectpredict and cat.n > 1:
            filtered = self.extract_support_matrices_satisfying_pprestrictions(
                self.from_list_to_matrix(candidates), self.must_perfectpredict, verbose=False)
            candidates = np.array([self.from_matrix_to_list(row) for row in filtered], dtype=self.list_dtype)
        return candidates

    @cached_property
    def unique_candidate_supports_as_compressed_integers(self):
        lists = self.unique_candidate_supports_as_compressed_lists
        if not lists.size:
            return np.empty(0, dtype=self.int_dtype)
        return self.from_list_to_integer(lists)

    @cached_property
    def unique_candidate_supports_as_compressed_matrices(self):
        return self.from_list_to_matrix(self.unique_candidate_supports_as_compressed_lists)

    def attempt_to_find_one_infeasible_support_among(self, candidates_as_lists, verbose=False, **kwargs):
        for labels in self.explore_candidates(candidates_as_lists, verbose=verbose):
            if not verdict(self.feasibleQ_from_tuple(labels, **kwargs)):
                return self.from_list_to_matrix(labels)
        return np.empty((0, self.nof_observed), dtype=self.matrix_dtype)

    @_answers
    def attempt_to_find_one_infeasible_support(self, **kwargs):
        return self.attempt_to_find_one_infeasible_support_among(self.unique_candidate_supports_as_compressed_lists, **kwargs)

    def no_infeasible_supports_among(self, candidates_as_lists, **kwargs):
        return not len(self.attempt_to_find_one_infeasible_support_among(candidates_as_lists, **kwargs))

    @_answers
    def no_infeasible_supports(self, **kwargs):
        return self.no_infeasible_supports_among(self.unique_candidate_supports_as_compressed_lists, **kwargs)

    def unique_infeasible_supports_as_integers_among(self, candidates_as_integers, verbose=False, **kwargs):
        return np.fromiter((n for n in self.explore_candidates(candidates_as_integers, verbose=verbose)
                            if not verdict(self.feasibleQ_from_integer(n, **kwargs))), self.int_dtype)

    def unique_infeasible_supports_as_integers_expanded_among(self, *args, **kwargs):
        return self.expand_integers_from_canonical_via_internal_party_relabelling(
            self.unique_infeasible_supports_as_integers_among(*args, **kwargs))

    @_answers
    def unique_infeasible_supports_as_compressed_integers(self, **kwargs):
        return self.unique_infeasible_supports_as_integers_among(self.unique_candidate_supports_as_compressed_integers, **kwargs)

    @_answers
    def unique_infeasible_supports_as_expanded_integers(self, **kwargs):
        return self.expand_integers_from_canonical_via_internal_party_relabelling(
            self.unique_infeasible_supports_as_compressed_integers(**kwargs))

    @_answers
    def unique_infeasible_supports_as_integers_unlabelled(self, **kwargs):
        return self.convert_integers_into_canonical_under_coherent_relabelling(
            self.unique_infeasible_supports_as_expanded_integers(**kwargs))

    def unique_infeasible_supports_as_expanded_matrices(self, **kwargs):
        return self.from_integer_to_matrix(self.unique_infeasible_supports_as_expanded_integers(**kwargs))

    def unique_infeasible_supports_as_compressed_matrices(self, **kwargs):
        return self.from_integer_to_matrix(self.unique_infeasible_supports_as_compressed_integers(**kwargs))


class SmartSupportTesting(SupportTesting):
    def __init__(self, parents_of, observed_cardinalities, nof_events, esep_relations, **kwargs):
        super().__init__(parents_of, observed_cardinalities, nof_events, **kwargs)
        self.esep_relations = tuple(esep_relations)
        self.dsep_relations = tuple((ab, C) for ab, C, D in self.esep_relations if not len(D))

    def infeasible_support_Q_due_to_esep_from_matrix(self, candidate_s):
        return any(does_this_esep_rule_out_this_support(*r, candidate_s) for r in self.esep_relations)

    def infeasible_support_Q_due_to_dsep_from_matrix(self, candidate_s):
        return any(does_this_dsep_rule_out_this_support(*r, candidate_s) for r in self.dsep_relations)

    def feasibleQ_from_matrix(self, occurring_events, **kwargs):
        if self.infeasible_support_Q_due_to_esep_from_matrix(occurring_events):
            return False
        return super().feasibleQ_from_matrix(occurring_events, **kwargs)

    def subSupportTester(self, n):
        if n == self.nof_events:
            return self
        return type(self)(self.parents_of, self.observed_cardinalities, n, self.esep_relations)

    @cached_property
    def _infeasible_compressed_supports_due_to_esep_picklist(self):
        return np.array([self.infeasible_support_Q_due_to_esep_from_matrix(m)
                         for m in self.unique_candidate_supports_as_compressed_matrices], dtype=bool)

    @cached_property
    def _infeasible_compressed_support_due_to_dsep_picklist(self):
        return np.array([self.infeasible_support_Q_due_to_dsep_from_matrix(m)
                         for m in self.unique_candidate_supports_as_compressed_matrices], dtype=bool)

    @cached_property
    def interesting_due_to_esep(self):
        return bool(np.any(self._infeasible_compressed_supports_due_to_esep_picklist
                           & ~self._infeasible_compressed_support_due_to_dsep_picklist))

    def _selected(self, level, excluded, representation):
        mask = (self._infeasible_compressed_supports_due_to_esep_picklist if level == 'esep'
                else self._infeasible_compressed_support_due_to_dsep_picklist)
        array = (self.unique_candidate_supports_as_compressed_integers if representation == 'integers'
                 else self.unique_candidate_supports_as_compressed_lists)
        return array[mask if excluded else ~mask]

    def _beyond(self, level, **kwargs):
        return self.unique_infeasible_supports_as_integers_among(self._selected(level, False, 'integers'), **kwargs)


# mDAG's two separation levels expose the same public views. Install only
# these explicitly enumerated legacy names; all views share one selection.
def _separation_views(level):
    def prop(name, fn):
        descriptor = cached_property(fn)
        descriptor.__set_name__(SmartSupportTesting, name)
        setattr(SmartSupportTesting, name, descriptor)

    def method(name, fn):
        fn.__name__ = name
        setattr(SmartSupportTesting, name, _answers(fn))

    for rep in ('lists', 'integers'):
        prop(f'unique_candidate_supports_not_infeasible_due_to_{level}_as_compressed_{rep}',
             lambda self, rep=rep: self._selected(level, False, rep))
    for extent in ('compressed', 'expanded'):
        def excluded(self, extent=extent):
            values = self._selected(level, True, 'integers')
            return values if extent == 'compressed' else self.expand_integers_from_canonical_via_internal_party_relabelling(values)
        stem = f'infeasible_supports_due_to_{level}_as_{extent}'
        prop(stem + '_integers', excluded)
        prop(stem + '_matrices', lambda self, excluded=excluded: self.from_integer_to_matrix(excluded(self)))

        def beyond(self, extent=extent, **kwargs):
            vals = self._beyond(level, **kwargs)
            return vals if extent == 'compressed' else self.expand_integers_from_canonical_via_internal_party_relabelling(vals)
        stem = f'unique_infeasible_supports_beyond_{level}_as_{extent}'
        method(stem + '_integers', beyond)
        method(stem + '_matrices', lambda self, beyond=beyond, **kw: self.from_integer_to_matrix(beyond(self, **kw)))

    method(f'unique_infeasible_supports_beyond_{level}_as_integers_unlabelled',
           lambda self, **kw: self.convert_integers_into_canonical_under_coherent_relabelling(
               self.expand_integers_from_canonical_via_internal_party_relabelling(self._beyond(level, **kw))))
    method(f'attempt_to_find_one_infeasible_support_beyond_{level}',
           lambda self, **kw: self.attempt_to_find_one_infeasible_support_among(self._selected(level, False, 'lists'), **kw))
    method(f'no_infeasible_supports_beyond_{level}',
           lambda self, **kw: self.no_infeasible_supports_among(self._selected(level, False, 'lists'), **kw))


for _level in ('dsep', 'esep'):
    _separation_views(_level)


class CumulativeSupportTesting:
    """mDAG's cumulative signatures retain the original per-size integer codes."""
    def __init__(self, parents_of, observed_cardinalities, max_nof_events, **kwargs):
        self.parents_of = parents_of
        self.observed_cardinalities = np.asarray(observed_cardinalities)
        self.nof_observed = len(parents_of)
        self.max_nof_events = max_nof_events
        self.kwargs = kwargs
        self._codec = SupportTester(parents_of, observed_cardinalities, max_nof_events)
        self.max_conceivable_events = self._codec.max_conceivable_events
        self.int_dtype = self._codec.int_dtype
        self.matrix_dtype = self._codec.matrix_dtype
        self.list_dtype = self._codec.list_dtype
        self.multi_index_shape = np.broadcast_to(self.max_conceivable_events, max_nof_events)
        self.repeated_observed_cardinalities = np.tile(self.observed_cardinalities, max_nof_events)

    def _all(self, view):
        for n in range(2, self.max_nof_events + 1):
            tester = SupportTesting(self.parents_of, self.observed_cardinalities, n, **self.kwargs)
            yield from getattr(tester, view)()

    @cached_property
    def all_infeasible_supports(self):
        return np.fromiter(self._all('unique_infeasible_supports_as_expanded_integers'), dtype=self.int_dtype)

    @cached_property
    def all_infeasible_supports_unlabelled(self):
        return np.fromiter(self._all('unique_infeasible_supports_as_integers_unlabelled'), dtype=self.int_dtype)

    @cached_property
    def all_infeasible_supports_compressed(self):
        return np.fromiter(self._all('unique_infeasible_supports_as_compressed_integers'), dtype=self.int_dtype)

    def from_list_to_matrix(self, supports_as_lists):
        return self._codec.from_list_to_matrix(supports_as_lists)

    def from_matrix_to_list(self, supports_as_matrices):
        return self._codec.from_matrix_to_list(supports_as_matrices)

    def from_integer_to_list(self, supports_as_integers):
        return self._codec.from_integer_to_list(supports_as_integers)

    def from_list_to_integer(self, supports_as_lists):
        return self._codec.from_list_to_integer(supports_as_lists)

    def from_integer_to_matrix(self, supports_as_integers):
        return self._codec.from_integer_to_matrix(supports_as_integers)

    def from_matrix_to_integer(self, supports_as_matrices):
        return self._codec.from_matrix_to_integer(supports_as_matrices)
