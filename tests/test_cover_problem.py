"""Physical source-copy orbits, projected roots and finite response assignments."""
from copy import deepcopy
from itertools import product
from pathlib import Path

import pytest

from classical_supports.witness.layout import Layout
from classical_supports.witness.antecedents import relaxed_roots as roots
from classical_supports.model import Case
from classical_supports.witness.problem import CoverProblem, ProblemLimit, build_problem, optimized_layouts


def w_geometry():
    case = Case.from_json((Path(__file__).parents[1] / "examples/triangle-w.json").read_text())
    layout = Layout(case)
    root, term = next(roots(layout, 3, 3, 90, 10_000, set()))
    compact, sites = next(optimized_layouts(layout, root))
    return case, compact, term, sites


def test_compacted_three_anchor_grid_and_unconditioned_pool():
    case, root, term, sites = w_geometry()
    assert len(sites) == 12 and {digit for _, ds in sites for digit in ds} == {0, 1}
    single = build_problem(case, root, sites, "single", root_term=term)
    pooled = build_problem(case, root, sites, "pooled", root_term=term)
    assert len(single.root.images) == 1 and len(pooled.root.images) == 8
    assert len(pooled.rows) < len(single.rows)
    assert all(any(not any(all(event[i] == value for i, value in factor)
                               for event in case.events) for factor in row.term) for row in pooled.rows)
    assert sum(1 for _ in single.cells()) == 2**9
    values = list(pooled.cells())
    assert len(values) == 2**12
    moved = next(v for v in values if not single.valid_cell(v) and pooled.counts(pooled.root, v))
    assert pooled.valid_cell(moved)
    assert {len(row.images) for row in pooled.rows} >= {4, 8}
    restored = CoverProblem.from_json(case, pooled.to_json())
    assert restored.root == pooled.root and restored.rows == pooled.rows


def test_selected_root_factorization_preserved_across_compaction():
    case = Case.from_graph(("A", "B"), events=[(0, 0), (1, 1)])
    layout = Layout(case)
    event = ((layout.site(0, (12, 12)), 1), (layout.site(1, (12, 12)), 1))
    root, sites = next(optimized_layouts(layout, event))
    grouped = (((0, 1), (1, 1)),)
    separate = (((0, 1),), ((1, 1),))
    for term in (grouped, separate):
        problem = build_problem(case, root, sites, "single", root_term=term)
        assert problem.root.term == term
        assert CoverProblem.from_json(case, problem.to_json()).root.blocks == problem.root.blocks
    with pytest.raises(ValueError, match="positive realization"):
        build_problem(case, root, sites, "single", root_term=(((0, 0), (1, 1)),))


def test_directed_mixed_domains_replay_response_consistency():
    case = Case.from_graph(("Y", "X"), cardinalities=(3, 2), arrows=[("X", "Y")],
                           events=[(0, 0), (2, 1)])
    layout = Layout(case)
    worlds = list(product(*(range(2) if "X" in [case.variables[v] for v in children] else (0,)
                            for children in case.source_children)))
    sites = layout.closure(layout.site(v, w) for v in range(2) for w in worlds)
    problem = build_problem(case, ((layout.site(0, worlds[0]), 0),), sites, "pooled")
    # Equal X outputs make Y contexts identical; unequal X outputs let them differ.
    y0, y1 = [i for i, (v, _) in enumerate(problem.sites) if v == 0]
    x0, x1 = [i for i, (v, _) in enumerate(problem.sites) if v == 1]
    realized = set(problem.cells())
    for cell in product(*(range(c) for c in problem.site_cards)):
        expected = cell[x0] != cell[x1] or cell[y0] == cell[y1]
        assert (cell in realized) == problem.valid_cell(cell) == expected
    assert len(realized) == 24
    with pytest.raises(ValueError, match="directed parent"):
        build_problem(case, problem.root.event, tuple(s for s in sites if s[0] == 0), "pooled")


def test_budgets_prefix_and_malformed_geometry():
    case, root, term, sites = w_geometry()
    with pytest.raises(ProblemLimit, match="max_symmetries"):
        build_problem(case, root, sites, "pooled", limits={"max_symmetries": 7})
    with pytest.raises(ProblemLimit, match="max_candidates"):
        build_problem(case, root, sites, "single", limits={"max_candidates": 200})
    prefix = build_problem(case, root, sites, "single", limits={"max_candidates": 200}, allow_truncated=True)
    assert prefix.rows and prefix.limits_reached == ("max_candidates",)
    restored = CoverProblem.from_json(case, prefix.to_json())
    assert restored.rows == prefix.rows and restored.limits_reached == prefix.limits_reached
    with pytest.raises(ProblemLimit, match="max_assignments"):
        list(prefix.cells(max_assignments=10))
    for field in ("sites", "root"):
        bad = deepcopy(prefix.to_json())
        bad[field][0][1][0] = bool(bad[field][0][1][0])
        with pytest.raises(ValueError):
            CoverProblem.from_json(case, bad)


def test_partial_layout_pools_only_permutations_preserving_the_sites():
    case = Case.from_graph(("A",), sources={"U": ("A",), "V": ("A",)}, cardinalities=(2,), events=[(0,)])
    sites = ((0, (8, 2)), (0, (9, 3)))
    root = ((sites[0], 0),)
    problem = build_problem(case, root, sites, "pooled")
    assert problem.actions == ((0, 1), (1, 0))
    assert problem.root.images == (((0, 0),), ((1, 0),))
    assert problem.rows[0].images == (((0, 1),), ((1, 1),))


def test_total_permutation_work_and_placement_storage_are_bounded():
    case, root, _, sites = w_geometry()
    with pytest.raises(ProblemLimit, match="geometry work limit"):
        build_problem(case, root, sites, "single", limits={"max_candidates": 1_000_001})
    with pytest.raises(ProblemLimit, match="max_action_work"):
        build_problem(case, root, sites, "pooled", limits={"max_action_work": 100})
    with pytest.raises(ProblemLimit, match="max_placement_literals"):
        build_problem(case, root, sites, "pooled", limits={"max_placement_literals": 24})
    with pytest.raises(ProblemLimit, match="time limit"):
        build_problem(case, root, sites, "single", deadline=0, allow_truncated=True)
