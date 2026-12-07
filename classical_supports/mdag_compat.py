"""NumPy support-testing interface for callers using mDAG's indexed parent lists.

Ordinary Boolean decisions use the shared district solver. Named clause queries
also support subclasses imposing extra equalities between response functions.
"""
from functools import cached_property
from itertools import combinations, product
from math import prod
from operator import index
import re

import numpy as np
from pysat.formula import IDPool
from pysat.solvers import Solver

from ._decision_grid import Grid
from .decision import is_compatible
from .model import Case


def verdict(result):
    return bool(result[0] if isinstance(result, tuple) else result)


def shrink_core(cnf_clauses, core_assumps):
    """Return a deletion-minimal inconsistent subset of the given assumptions."""
    core = list(dict.fromkeys(core_assumps))
    with Solver(bootstrap_with=cnf_clauses) as solver:
        for lit in tuple(core):
            trial = [item for item in core if item != lit]
            if not solver.solve(assumptions=trial):
                core = trial
    return core


def infer_automorphisms(parents_of):
    from networkx import DiGraph
    from networkx.algorithms.isomorphism import DiGraphMatcher

    graph = DiGraph()
    n = len(parents_of)
    graph.add_nodes_from(range(n), observed=True)
    for v, parents in enumerate(parents_of):
        for p in parents:
            graph.add_node(p, observed=p < n)
            graph.add_edge(p, v)
    matches = DiGraphMatcher(graph, graph, node_match=lambda a, b: a == b)
    return tuple(sorted({tuple(m[i] for i in range(n)) for m in matches.isomorphisms_iter()}))


def _dtype(bound):
    return np.min_scalar_type(bound) if bound <= np.iinfo(np.uint64).max else np.dtype(object)


def _digits(numbers, bases, dtype):
    values = np.asarray(numbers)
    if values.dtype.kind in "iu" and all(int(base) < 2**64 for base in bases):
        # A small-typed label can still have a radix larger than its dtype.
        values = values.astype(np.uint64, copy=False)
    else:
        values = values.astype(object, copy=False)
    result = np.empty(values.shape + (len(bases),), dtype=dtype)
    for i in reversed(range(len(bases))):
        base = int(bases[i])
        result[..., i] = values % base
        values = values // base
    return result


def _number(digits, bases, dtype):
    digits = np.asarray(digits)
    if digits.ndim == 0 or digits.shape[-1] != len(bases):
        raise ValueError("wrong trailing digit count")
    values = np.zeros(digits.shape[:-1], dtype=dtype)
    for i, base in enumerate(bases):
        values = values * int(base) + digits[..., i].astype(dtype)
    return values[()] if isinstance(values, np.ndarray) and values.ndim == 0 else values


class SupportTester:
    def __init__(self, parents_of, observed_cardinalities, nof_events, **kwargs):
        self.parents_of = tuple(tuple(map(index, group)) for group in parents_of)
        self.nof_observed = len(self.parents_of)
        if len(observed_cardinalities) != self.nof_observed or not all(self.parents_of):
            raise ValueError("expected one nonempty parent list per observed variable")
        self.nof_events = index(nof_events)
        cards = tuple(map(index, observed_cardinalities))
        if self.nof_events < 0 or not cards or min(cards) < 1:
            raise ValueError("expected positive observed cardinalities and a nonnegative event count")
        self.nof_latent = max(max(group) for group in self.parents_of) + 1 - self.nof_observed
        self.observed_cardinalities = np.array(cards)
        self.observed_cardinalities_ranges = list(map(range, cards))
        self.latent_cardinalities = np.full(self.nof_latent, self.nof_events, dtype=int)
        self.observed_and_latent_cardinalities = cards + (self.nof_events,) * self.nof_latent
        self.max_conceivable_events = prod(cards)
        self.matrix_dtype = self.observed_cardinalities.dtype
        self.list_dtype = _dtype(self.max_conceivable_events)
        self.int_dtype = _dtype(self.max_conceivable_events ** self.nof_events)
        self.event_cardinalities = np.full(self.nof_events, self.max_conceivable_events)
        self.repeated_observed_cardinalities = np.tile(self.observed_cardinalities, self.nof_events)
        self.relevant_parent_cardinalities = [
            tuple(self.observed_and_latent_cardinalities[p] for p in group)
            for group in self.parents_of]
        self.binary_variables = {i for i, card in enumerate(cards) if card == 2}
        self.nonbinary_variables = set(range(self.nof_observed)) - self.binary_variables
        self.vpool = IDPool()
        self._selector_ids = set()

    @cached_property
    def conceivable_events_range(self):
        return np.arange(self.max_conceivable_events, dtype=self.list_dtype)

    def from_list_to_matrix(self, supports_as_lists):
        return _digits(supports_as_lists, self.observed_cardinalities, self.matrix_dtype)

    def from_matrix_to_list(self, supports_as_matrices):
        return _number(supports_as_matrices, self.observed_cardinalities, self.list_dtype)

    def from_list_to_integer(self, supports_as_lists):
        return _number(supports_as_lists, self.event_cardinalities, self.int_dtype)

    def from_integer_to_list(self, supports_as_integers):
        return _digits(supports_as_integers, self.event_cardinalities, self.list_dtype)

    def from_matrix_to_integer(self, supports_as_matrices):
        return self.from_list_to_integer(self.from_matrix_to_list(supports_as_matrices))

    def from_integer_to_matrix(self, supports_as_integers):
        return self.from_list_to_matrix(self.from_integer_to_list(supports_as_integers))

    def _key(self, v, values):
        return tuple(values[p] for p in self.parents_of[v])

    def var(self, idx, val, par):
        val = index(val)
        binary = idx in self.binary_variables
        name = f"v[{idx}]_{tuple(map(index, par))}=={0 if binary else val}"
        literal = self.vpool.id(name)
        return -literal if binary and val == 1 else literal

    def reverse_var(self, id):
        name = self.vpool.obj(abs(id))
        if id > 0:
            return name
        node = int(name[2:name.index("]")])
        return name[:-1] + "1" if node in self.binary_variables else name.replace("==", "!=")

    def reverse_vars(self, stuff):
        if np.isscalar(stuff):
            return self.reverse_var(index(stuff))
        return [self.reverse_vars(item) for item in stuff]

    def _prob(self, literals):
        names = [re.sub(r"_\([^)]*\)", "", self.reverse_var(lit)) for lit in literals]
        return "P(" + ", ".join(names) + ")"

    def make_P_from_negatives(self, forbidden_clause_OR):
        return self._prob(-lit for lit in forbidden_clause_OR) + "=0"

    def make_P_from_positives(self, positive_events_AND):
        return self._prob(positive_events_AND) + ">0"

    @cached_property
    def at_least_one_outcome(self):
        return [[self.var(v, y, par) for y in self.observed_cardinalities_ranges[v]]
                for v in sorted(self.nonbinary_variables)
                for par in product(*map(range, self.relevant_parent_cardinalities[v]))]

    def forbidden_event_clauses(self, event):
        row = tuple(map(int, self.from_list_to_matrix(event)))
        return [[-self.var(v, y, self._key(v, row + world)) for v, y in enumerate(row)]
                for world in product(range(self.nof_events), repeat=self.nof_latent)]

    def forbidden_events_clauses(self, occurring_events):
        allowed = set(map(int, self.from_matrix_to_list(occurring_events)))
        return [clause for event in range(self.max_conceivable_events) if event not in allowed
                for clause in self.forbidden_event_clauses(event)]

    def positive_outcome_clause(self, world, outcomes):
        values = tuple(outcomes) + (world,) * self.nof_latent
        clauses = []
        for v, y in enumerate(outcomes):
            key = self._key(v, values)
            clauses.append([self.var(v, y, key)])
            if v in self.nonbinary_variables:
                clauses.extend([-self.var(v, other, key)] for other in
                               self.observed_cardinalities_ranges[v] if other != y)
        return clauses

    def array_of_positive_outcomes(self, occurring_events):
        return [unit for i, row in enumerate(occurring_events)
                for unit in self.positive_outcome_clause(i, tuple(row))]

    def _solve(self, forbidden_event_clauses, core_literals, return_model, *, _event_groups=None, **kwargs):
        """Hook for response-table equalities and historical named SAT models."""
        clauses = list(self.at_least_one_outcome)
        guards = {}
        for clause in forbidden_event_clauses:
            if return_model:
                guard = self.vpool.id(("forbidden", tuple(clause)))
                guards[guard] = clause
                clauses.append([*clause, -guard])
            else:
                clauses.append(clause)
        self._selector_ids.update(guards)
        assumptions = [*core_literals, *guards]
        with Solver(bootstrap_with=clauses, **kwargs) as solver:
            # Some selectable backends (e.g. Kissat) silently ignore assumptions.
            # Permanent units make the user's backend solve the actual query.
            for literal in assumptions:
                solver.add_clause([literal])
            result = solver.solve()
            if not return_model:
                return result
            if result:
                return True, [self.reverse_var(lit) for lit in solver.get_model()
                              if abs(lit) not in self._selector_ids]
        # Extract the core from the unguarded query inputs on a backend with
        # assumption support. Permanent units cannot be used for core extraction.
        with Solver(name="g4", bootstrap_with=clauses) as core_solver:
            if core_solver.solve(assumptions=assumptions):
                raise RuntimeError("solver disagreement on the indexed support query")
            seed = core_solver.get_core() or assumptions
        core = shrink_core(clauses, seed)
        positive = set(core) - guards.keys()
        zero = sorted({self.make_P_from_negatives(guards[guard]) for guard in core if guard in guards})
        if _event_groups is None:
            antecedent = self.make_P_from_positives(sorted(positive))
        else:
            # A literal shared by multiple anchors can be supplied by any one
            # of them. Keeping every contributing full event is a sound strengthening.
            factors = []
            for row, literals in _event_groups:
                if positive.intersection(literals):
                    names = ", ".join(f"v[{v}]=={y}" for v, y in enumerate(row))
                    factors.append(f"P({names})")
            antecedent = " ".join(factors) + ">0" if factors else "1>0"
        return False, [antecedent, *zero]

    def _case(self, allowed):
        n = self.nof_observed
        names = [f"v{i}" for i in range(n)]
        nodes = [{"id": names[v], "parents": [names[p] for p in group if p < n]}
                 for v, group in enumerate(self.parents_of)]
        latents = sorted({p for group in self.parents_of for p in group if p >= n})
        sources = [{"id": f"h{p}", "children": [names[v] for v, group in enumerate(self.parents_of) if p in group]}
                   for p in latents]
        return Case.from_dict({"version": 2, "graph": {"observed": nodes, "sources": sources},
                               "support": {"order": names, "events": [list(row) for row in sorted(allowed)],
                                           "cardinalities": self.observed_cardinalities.tolist()}})

    @cached_property
    def _uses_standard_clauses(self):
        # Subclasses may deliberately share the local tables of different parties.
        hooks = ("var", "at_least_one_outcome", "positive_outcome_clause",
                 "array_of_positive_outcomes", "forbidden_event_clauses", "forbidden_events_clauses", "_solve")
        return all(getattr(type(self), name) is getattr(SupportTester, name) for name in hooks)

    def potentially_feasibleQ_from_matrix_pair(self, definitely_occurring_events_matrix,
                                               potentially_occurring_events_matrix, return_model=False, **kwargs):
        required = [tuple(map(index, row)) for row in definitely_occurring_events_matrix]
        allowed = {tuple(map(index, row)) for row in potentially_occurring_events_matrix}
        if len(required) != self.nof_events or not set(required) <= allowed:
            raise AssertionError("expected the declared number of definite events, all in the potential support")
        all_private_declared = all(any(p >= self.nof_observed for p in group) for group in self.parents_of)
        if self._uses_standard_clauses and not return_model and all_private_declared and allowed:
            case = self._case(allowed)
            options = dict(kwargs)
            solver_name = options.pop("name", "g4")
            anchors = tuple(sorted(set(required)))
            grid = Grid(case, "district", anchors)
            # The legacy decision interface has no user-supplied work cutoff.
            # Each failed iteration adds at least one new (world, event) cut.
            # Use the actual district bounds without constructing that product.
            max_cuts = grid.world_count * (self.max_conceivable_events - len(allowed))
            slots = sum(grid.entries)
            storage = "sparse" if slots > 1_000_000 else "auto"
            # Sparse contexts use at most one positive literal per alphabet value.
            allocation_budget = sum(c * n for c, n in zip(case.cards, grid.entries))
            return is_compatible(case, required=anchors, storage=storage,
                                 max_worlds=grid.world_count, max_cuts=max_cuts,
                                 max_iterations=max_cuts + 1, max_entries=allocation_budget,
                                 solver_name=solver_name, solver_options=options)
        forbidden = self.forbidden_events_clauses(np.asarray(sorted(allowed)).reshape(-1, self.nof_observed))
        units = [lit for [lit] in self.array_of_positive_outcomes(required)]
        if return_model and type(self)._solve is SupportTester._solve:
            groups = [(row, [lit for [lit] in self.positive_outcome_clause(i, row)])
                      for i, row in enumerate(required)]
            return self._solve(forbidden, units, True, _event_groups=groups, **kwargs)
        return self._solve(forbidden, units, return_model, **kwargs)

    def feasibleQ_from_matrix(self, occurring_events, return_model=False, **kwargs):
        return self.potentially_feasibleQ_from_matrix_pair(occurring_events, occurring_events,
                                                          return_model=return_model, **kwargs)

    def feasibleQ_from_tuple(self, occurring_events_as_tuple, **kwargs):
        return self.feasibleQ_from_matrix(self.from_list_to_matrix(occurring_events_as_tuple), **kwargs)

    def feasibleQ_from_integer(self, occurring_events_as_integer, **kwargs):
        return self.feasibleQ_from_matrix(self.from_integer_to_matrix(occurring_events_as_integer), **kwargs)

    def subSupportTester(self, n):
        return self if n == self.nof_events else type(self)(self.parents_of, self.observed_cardinalities, n)

    def feasibleQ_from_matrix_CONSERVATIVE(self, occurring_events, min_definite=2, max_definite=np.inf,
                                           always_include=(), **kwargs):
        fixed = tuple(map(tuple, always_include))
        extra = sorted(set(map(tuple, occurring_events)) - set(fixed))
        for count in range(max(2, min_definite, len(fixed)), int(min(len(occurring_events), max_definite)) + 1):
            tester = self.subSupportTester(count)
            for rows in combinations(extra, count - len(fixed)):
                result = tester.potentially_feasibleQ_from_matrix_pair(fixed + rows, occurring_events, **kwargs)
                if not verdict(result):
                    return result
        return (True, []) if kwargs.get("return_model") else True

    @staticmethod
    def generate_supports_satisfying_pp_restriction(i, pp_vector, candidate_support_matrices, **kwargs):
        from .mdag_catalogue import generate_supports_satisfying_pp_restriction
        return generate_supports_satisfying_pp_restriction(i, pp_vector, candidate_support_matrices, **kwargs)

    def extract_support_matrices_satisfying_pprestrictions(self, candidate_support_matrices_raw,
                                                           pp_restrictions, verbose=True):
        from .mdag_catalogue import extract_support_matrices_satisfying_pprestrictions
        return extract_support_matrices_satisfying_pprestrictions(self, candidate_support_matrices_raw,
                                                                 pp_restrictions, verbose)


def one_off(parents_of, support_as_matrix, definite_events=(), stclass=SupportTester, **kwargs):
    """Renumber the observed outcomes in each column, including the definite rows."""
    matrix = np.asarray(support_as_matrix)
    maps = [{v: i for i, v in enumerate(np.unique(column))} for column in matrix.T]
    def encode(rows):
        try:
            return np.array([[m[v] for m, v in zip(maps, row, strict=True)] for row in rows])
        except KeyError as exc:
            raise ValueError(f"outcome {exc} is absent from the allowed support") from None

    tester = stclass(parents_of, tuple(map(len, maps)), len(definite_events) or len(matrix))
    allowed = encode(matrix)
    if len(definite_events):
        return tester.potentially_feasibleQ_from_matrix_pair(encode(definite_events), allowed, **kwargs)
    return tester.feasibleQ_from_matrix(allowed, **kwargs)
