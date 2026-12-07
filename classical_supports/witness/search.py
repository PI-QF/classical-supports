"""Choose an antecedent and layout, fit its conclusions, and compare checked objectives."""

from itertools import zip_longest
from math import prod
from time import monotonic

from .layout import Layout, layouts
from .antecedents import antecedents, select_anchors
from .refutation import find_refutation_cover, from_refutation as lift_refutation
from ..decision import _Limit, _deadline, decide
from ..probability import distribution, noisy_support, rational
from .guarantee import fit_guarantee
from .fitting import fit_cover
from .receipt import envelope
from .noise import compare_crossings, noise_crossing
from .problem import ProblemLimit, build_problem, optimized_layouts
from .readable import fit_tree

_COMMON = dict(max_anchors=3, max_root_literals=3, max_worlds=32, max_outcomes=65_536,
               max_proposals=10_000, max_symmetries=4096, max_placement_literals=1_000_000,
               max_action_work=10_000_000)
_TREE = dict(max_roots=90, max_layouts=180, max_layout_sites=9, max_assignments=512,
             max_cylinder=4, max_candidates=3000, max_interpretations=6000, max_states=200)
_FRACTIONAL = dict(max_roots=4, max_layouts=6, max_layout_sites=12, max_assignments=65_536,
                   max_cylinder=6, max_candidates=100_000, max_interpretations=100_000,
                   max_matrix_entries=4_000_000, max_incidence_work=20_000_000, max_iterations=128, max_clauses=500_000,
                   max_proof_literals=2_000_000)


def _geometries(layout, candidates, readable, limits, reached, stats):
    """Visit small proof layouts in order, or interleave optimized layouts across roots."""
    def for_root(root, term):
        if readable:
            for sites in layouts(layout, root, limits["max_worlds"], limits["max_layout_sites"], reached):
                yield root, sites, term
        else:
            for compact, sites in optimized_layouts(layout, root, limits, reached):
                yield compact, sites, term

    pending = []
    for root, term in candidates:
        if stats["roots_tried"] >= limits["max_roots"]:
            reached.add("max_roots")
            break
        stats["roots_tried"] += 1
        choices = for_root(root, term)
        if readable:
            yield from choices
        else:
            first = next(choices, None)
            if first is not None:
                yield first
                pending.append(choices)
    for group in zip_longest(*pending):
        yield from (choice for choice in group if choice is not None)


def _probes(case, target, goal, noise_levels):
    if goal == "white_noise":
        if target is not None:
            raise ValueError("white_noise uses the uniform law on the support and uniform noise")
        if isinstance(noise_levels, (str, bytes)):
            raise ValueError("noise_levels must be a sequence of noise fractions")
        levels = ("1/8", "1/4", "1/2") if noise_levels is None else tuple(noise_levels)
        if not levels:
            raise ValueError("noise_levels must contain at least one noise fraction")
        return tuple((level, noisy_support(case, level)) for level in dict.fromkeys(map(rational, levels)))
    if noise_levels is not None:
        raise ValueError("noise_levels applies to white_noise")
    if goal == "target_gap" and target is None:
        raise ValueError("target_gap requires a target distribution")
    masses = noisy_support(case, 0) if target is None else distribution(case, target)
    return ((None, masses),)


def _best(goal, candidate, best):
    if goal == "white_noise":
        return (candidate["threshold"]["status"] != "not-violated-at-zero"
                and (best is None or compare_crossings(candidate["threshold"], best["threshold"]) > 0))
    gap = rational(candidate["gap"])
    return gap > 0 and (best is None or gap > rational(best["gap"]))


def _search(case, goal, target, anchors, relax, placements, backend, search, time_limit,
            noise_levels, options):
    readable = goal == "readable"
    method = "tree" if readable else "fractional"
    defaults = {**_COMMON, **(_TREE if readable else _FRACTIONAL)}
    if extra := options.keys() - defaults.keys():
        raise ValueError(f"unsupported {goal} options: {', '.join(sorted(extra))}")
    fixed = anchors is not None
    anchors = select_anchors(case, anchors)
    if fixed:
        defaults["max_anchors"] = len(anchors)
    limits = {**defaults, **options}
    if any(type(v) is not int or v < 0 for v in limits.values()):
        raise ValueError("search limits must be nonnegative integers")
    end = _deadline(time_limit)
    stats = {"roots_tried": 0, "layouts_tried": 0, "fits_tried": 0, "strategy": search,
             "limits": limits}
    reached = set()
    if prod(case.cards) > limits["max_outcomes"]:
        reached.add("max_outcomes")
    zero = {k for k in ("max_roots", "max_anchors", "max_layouts")
            if limits[k] == 0}
    if not readable:
        zero.update(k for k in ("max_proof_literals", "max_clauses") if limits[k] == 0)
    reached.update(zero)
    best = None

    def finish():
        result = best or envelope(case, goal, method, status="unknown",
                                  reason="no strict witness in the searched family and budget")
        result["search"] = {**stats, "limits_reached": sorted(reached)}
        return result

    if reached:
        return finish()
    probes = _probes(case, target, goal, noise_levels)
    layout = Layout(case)
    candidates = antecedents(layout, anchors, relax, limits, reached, fixed=fixed)
    geometries = _geometries(layout, candidates, readable, limits, reached, stats)
    for root, sites, term in geometries:
        if stats["layouts_tried"] >= limits["max_layouts"]:
            reached.add("max_layouts")
            break
        if end is not None and monotonic() >= end:
            reached.add("time_limit")
            break
        stats["layouts_tried"] += 1
        try:
            problem = build_problem(case, root, sites, placements, limits=limits, root_term=term,
                                    allow_truncated=readable, deadline=end)
            reached.update(problem.limits_reached)
            if limits["max_cylinder"] < len(sites):
                reached.add("max_cylinder")
            for level, masses in probes:
                stats["fits_tried"] += 1
                if readable:
                    candidate = fit_tree(problem, masses, limits, reached, end)
                else:
                    candidate = fit_cover(problem, masses, backend=backend, limits=limits, deadline=end)
                if candidate is None:
                    continue
                if goal == "white_noise":
                    candidate["fit_noise"] = str(level)
                    candidate["threshold"] = noise_crossing(case, candidate["inequality"])
                if _best(goal, candidate, best):
                    best = envelope(case, goal, method, **candidate)
                    if search == "first":
                        return finish()
        except (ProblemLimit, _Limit) as error:
            reached.add(str(error))
    return finish()


def discover_witness(case, *, goal="readable", target=None, anchors=None, forbidden=None,
                     placements=None, backend="auto", relax=True, search=None, noise_levels=None,
                     from_refutation=False, refutation=None, time_limit=None, **limits):
    """Discover a checked inequality. See docs/witnesses.md for goals and search scope."""
    if goal not in ("readable", "target_gap", "white_noise", "anchor_guarantee"):
        raise ValueError("unknown witness goal")
    if backend not in ("auto", "enumerate", "sat"):
        raise ValueError("backend must be auto, enumerate or sat")
    if type(relax) is not bool or type(from_refutation) is not bool:
        raise ValueError("relax and from_refutation must be Boolean")
    if goal == "anchor_guarantee" or from_refutation or refutation is not None:
        if (placements is not None or target is not None or noise_levels is not None
                or search is not None or not relax):
            raise ValueError("these options require a relaxed or intact layout search")
        if goal == "anchor_guarantee" and not from_refutation and refutation is None:
            return fit_guarantee(case, anchors=anchors, forbidden=forbidden, backend=backend,
                                 time_limit=time_limit, **limits)
        if goal != "readable" or forbidden is not None or backend != "auto":
            raise ValueError("a refutation supplies a readable full-anchor proof")
        if refutation is not None:
            if anchors is not None or time_limit is not None:
                raise ValueError("a supplied refutation already specifies its anchors")
            return lift_refutation(case, refutation, **limits)
        if time_limit is not None:
            limits["timeout"] = time_limit
        if anchors is None:
            return find_refutation_cover(case, **limits)
        decision = decide(case, mode="fraser", required=select_anchors(case, anchors), **limits)
        if decision["status"] == "incompatible":
            replay = {k: v for k, v in limits.items() if k in ("max_worlds", "max_entries", "max_proof_literals")}
            return lift_refutation(case, decision, **replay)
        return envelope(case, goal, "anchor", status="unknown", reason=decision["status"],
                        evidence={"decision": decision})
    if forbidden is not None:
        raise ValueError("forbidden restricts the complete outcomes used by anchor_guarantee")
    readable = goal == "readable"
    if placements is None:
        placements = "single" if readable else "pooled"
    if placements not in ("single", "pooled") or readable and (placements != "single" or backend == "sat"):
        raise ValueError("a readable tree uses a single placement and enumerated branches")
    search = search if search is not None else ("first" if readable else "best")
    if search not in ("first", "best"):
        raise ValueError("search must be first or best")
    return _search(case, goal, target, anchors, relax, placements, backend, search,
                   time_limit, noise_levels, limits)
