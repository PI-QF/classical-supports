"""Indexed observable cylinders and their incidence on deterministic evaluations."""
from dataclasses import dataclass
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod
from time import monotonic
import json

from .layout import Layout, decode_event, encode_event, encode_site, factor_json, factor_tuple
from .layout import layouts


class ProblemLimit(RuntimeError):
    """The requested finite problem exceeds a construction or enumeration budget."""


_DEFAULTS = {
    "max_layout_sites": 16, "max_worlds": 64, "max_cylinder": 6,
    "max_candidates": 100_000, "max_interpretations": 100_000,
    "max_symmetries": 4096, "max_assignments": 65_536, "max_placement_literals": 1_000_000,
    "max_action_work": 10_000_000,
}


def _limit(limits, name):
    value = (limits or {}).get(name, _DEFAULTS[name])
    if type(value) is not int or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer")
    return value


def _domains(layout, sites):
    labels = [set() for _ in layout.case.sources]
    for site in sites:
        for h, digit in layout.draws(site):
            labels[h].add(digit)
    return tuple(tuple(sorted(ds)) if ds else (0,) for ds in labels)


def optimized_layouts(layout, root, limits=None, reached=None):
    """Yield (root, sites), compacting active labels independently at each source."""
    domains = _domains(layout, dict(root))
    maps = tuple({value: i for i, value in enumerate(ds)} for ds in domains)
    root = tuple(sorted(((node, tuple(maps[h][digit] for h, digit in
                                     zip(layout.ancestors[node], digits, strict=True))), value)
                        for (node, digits), value in root))
    cards = tuple(map(len, domains))
    max_sites = _limit(limits, "max_layout_sites")
    max_worlds = _limit(limits, "max_worlds")
    reached = set() if reached is None else reached
    world_count = prod(cards)
    site_count = sum(prod(cards[h] for h in anc) for anc in layout.ancestors)
    if world_count > max_worlds:
        reached.add("max_worlds")
    if site_count > max_sites:
        reached.add("max_layout_sites")
    full = None
    if world_count <= max_worlds and site_count <= max_sites:
        full = layout.closure((v, digits) for v, anc in enumerate(layout.ancestors)
                              for digits in product(*(range(cards[h]) for h in anc)))
        yield root, full
    for sites in layouts(layout, root, max_worlds, max_sites, reached):
        if sites != full:
            yield root, sites


@dataclass(frozen=True, slots=True)
class Row:
    event: tuple
    term: tuple
    blocks: tuple
    images: tuple


@dataclass(slots=True)
class CoverProblem:
    case: object
    layout: Layout
    sites: tuple
    placements: str
    root: Row
    rows: tuple
    site_cards: tuple
    parent_indices: tuple
    direct_inputs: tuple
    actions: tuple
    max_assignments: int
    limits: dict
    allow_truncated: bool
    limits_reached: tuple

    def valid_cell(self, values):
        if (type(values) not in (tuple, list) or len(values) != len(self.sites) or
                any(type(x) is not int or not 0 <= x < card for x, card in
                    zip(values, self.site_cards, strict=True))):
            return False
        if self.placements == "single" and not self.counts(self.root, values):
            return False
        entries = {}
        for i, (node, _) in enumerate(self.sites):
            key = node, self.direct_inputs[i], tuple(values[p] for p in self.parent_indices[i])
            if entries.setdefault(key, values[i]) != values[i]:
                return False
        return True

    def to_json(self):
        return {"sites": [encode_site(s) for s in self.sites], "root": encode_event(self.root.event),
                "root_term": factor_json(self.root.term), "placements": self.placements,
                "limits": dict(self.limits), "allow_truncated": self.allow_truncated}

    @classmethod
    def from_json(cls, case, geometry, *, deadline=None):
        """Regenerate the entire deterministic pool, including any bounded prefix."""
        fields = {"sites", "root", "root_term", "placements", "limits", "allow_truncated"}
        if (type(geometry) is not dict or geometry.keys() != fields or
                type(geometry["sites"]) is not list or type(geometry["root"]) is not list or
                type(geometry["root_term"]) is not list or type(geometry["limits"]) is not dict or
                geometry["limits"].keys() != _DEFAULTS.keys()):
            raise ValueError("invalid cover geometry")
        if len(geometry["sites"]) > 64 or len(geometry["root"]) > len(geometry["sites"]):
            raise ValueError("encoded layout exceeds replay limit")
        sites = []
        for encoded in geometry["sites"]:
            if type(encoded) is not list or len(encoded) != 2 or type(encoded[1]) is not list:
                raise ValueError("invalid encoded site")
            sites.append((encoded[0], tuple(encoded[1])))
        if any(type(r) is not list or len(r) != 3 or type(r[1]) is not list for r in geometry["root"]):
            raise ValueError("invalid encoded root")
        term = geometry["root_term"]
        if (len(term) > len(sites) or any(type(g) is not list or not 0 < len(g) <= len(sites)
                or any(type(pair) is not list or len(pair) != 2 or
                       any(type(x) is not int for x in pair) for pair in g) for g in term)):
            raise ValueError("invalid root factorization")
        limits = geometry["limits"]
        problem = build_problem(case, decode_event(geometry["root"]), sites, geometry["placements"],
                                root_term=factor_tuple(term), limits=limits,
                                allow_truncated=geometry["allow_truncated"], deadline=deadline)
        if json.dumps(problem.to_json(), sort_keys=True) != json.dumps(geometry, sort_keys=True):
            raise ValueError("noncanonical cover geometry")
        return problem

    @staticmethod
    def counts(row, values):
        return sum(all(values[i] == v for i, v in image) for image in row.images)

    def cells(self, max_assignments=None):
        """Yield feasible named output vectors. Each extends to total response functions."""
        bound = self.max_assignments if max_assignments is None else max_assignments
        if type(bound) is not int or bound < 0:
            raise ValueError("max_assignments must be a nonnegative integer")
        fixed = dict(self.root.images[0]) if self.placements == "single" else {}
        if prod(1 if i in fixed else card for i, card in enumerate(self.site_cards)) > bound:
            raise ProblemLimit("max_assignments")
        domains = [(fixed[i],) if i in fixed else range(card) for i, card in enumerate(self.site_cards)]
        # Only pairs with the same node and direct source copies could refer
        # to the same response. Compare their realized parent values as well.
        prior = {}
        checks = []
        for i, ((node, _), draws) in enumerate(zip(self.sites, self.direct_inputs, strict=True)):
            group = prior.setdefault((node, draws), [])
            for j in group:
                checks.append((i, j, tuple(zip(self.parent_indices[i], self.parent_indices[j], strict=True))))
            group.append(i)
        for values in product(*domains):
            if all(values[i] == values[j] or any(values[p] != values[q] for p, q in parents)
                   for i, j, parents in checks):
                yield values


def _actions(layout, sites, placements, limit, spend):
    identity = tuple(range(len(sites)))
    if placements == "single":
        return (identity,)
    domains = _domains(layout, sites)
    if prod(factorial(len(d)) for d in domains) > limit:
        raise ProblemLimit("max_symmetries")
    pos = {s: i for i, s in enumerate(sites)}
    actions = set()
    cost = sum(map(len, domains)) + sum(len(digits) + 1 for _, digits in sites)
    for images in product(*(permutations(d) for d in domains)):
        spend(cost)
        maps = tuple(dict(zip(ds, image, strict=True)) for ds, image in zip(domains, images, strict=True))
        moved = [(n, tuple(maps[h][v] for h, v in zip(layout.ancestors[n], digits, strict=True)))
                 for n, digits in sites]
        if all(s in pos for s in moved):
            actions.add(tuple(pos[s] for s in moved))
    return tuple(sorted(actions))


def build_problem(case, root, sites, placements, *, limits=None, root_term=None, allow_truncated=False, deadline=None):
    """Build the finite support-zero pool on a parent-closed, named set of sites.

    A pooled row averages the distinct images under source-copy permutations
    that preserve the layout. Independent draws make every image have the
    same physical monomial. A single row uses its representative only.
    """
    if placements not in ("single", "pooled"):
        raise ValueError("placements must be single or pooled")
    if type(allow_truncated) is not bool:
        raise ValueError("allow_truncated must be boolean")
    limits = {name: _limit(limits, name) for name in _DEFAULTS}
    ceilings = {"max_candidates": 1_000_000, "max_interpretations": 1_000_000,
                "max_symmetries": 16_384, "max_placement_literals": 4_000_000,
                "max_action_work": 20_000_000}
    if any(limits[k] > bound for k, bound in ceilings.items()):
        raise ProblemLimit("geometry work limit")
    layout = Layout(case)
    sites, root = tuple(sites), tuple(root)
    if len(sites) > min(64, limits["max_layout_sites"]):
        raise ProblemLimit("max_layout_sites")
    if not sites or any(not layout.valid_site(s) for s in sites) or len(set(sites)) != len(sites):
        raise ValueError("invalid or duplicate sites")
    canonical = layout.closure(sites)
    if len(canonical) != len(sites):
        raise ValueError("sites must contain all directed parent sites")
    sites = canonical
    pos = {s: i for i, s in enumerate(sites)}
    if (not root or len(dict(root)) != len(root) or
            any(not layout.valid_site(s) or s not in pos or type(v) is not int
                or not 0 <= v < case.cards[s[0]] for s, v in root)):
        raise ValueError("invalid root event")
    root = tuple(sorted(root))
    site_cards = tuple(case.cards[n] for n, _ in sites)
    parents = tuple(tuple(pos[q] for q in layout.parent_sites(s)) for s in sites)
    direct = tuple(tuple(dict(layout.draws(s))[h] for h in case.source_parents[s[0]]) for s in sites)
    remaining_work = limits["max_action_work"]

    def spend(cost):
        nonlocal remaining_work
        if deadline is not None and monotonic() >= deadline:
            raise ProblemLimit("time limit")
        remaining_work -= cost
        if remaining_work < 0:
            raise ProblemLimit("max_action_work")

    spend(0)
    actions = _actions(layout, sites, placements, limits["max_symmetries"], spend)

    @cache
    def supported(factor):
        return any(all(e[n] == value for n, value in factor) for e in case.events)

    def orbit(indexed):
        spend(len(actions) * len(indexed))
        return tuple(sorted({tuple(sorted((action[i], v) for i, v in indexed)) for action in actions}))

    def as_row(event, blocks, images):
        values = dict(event)
        term = tuple(sorted(tuple(sorted((s[0], values[s]) for s in block)) for block in blocks))
        return Row(event, term, blocks, images)

    max_interpretations = _limit(limits, "max_interpretations")
    max_candidates = _limit(limits, "max_candidates")
    candidates = interpretations = 0

    def partitions(event):
        nonlocal interpretations
        for groups in layout.factorizations(event):
            spend(0)
            interpretations += 1
            if interpretations > max_interpretations:
                raise ProblemLimit("max_interpretations")
            yield tuple(sorted(tuple(sorted(s for s, _ in group)) for group in groups))

    indexed_root = tuple(sorted((pos[s], v) for s, v in root))
    root_images = orbit(indexed_root)
    root_rows = (as_row(root, p, root_images) for p in partitions(root))
    root_row = max((r for r in root_rows if all(map(supported, r.term)) and
                    (root_term is None or r.term == root_term)),
                   key=lambda r: (len(r.term), r.term), default=None)
    if root_row is None:
        raise ValueError("root lacks a physically factorizable positive realization")
    fixed = dict(indexed_root) if placements == "single" else {}
    max_size = min(len(sites), _limit(limits, "max_cylinder"))
    rows, seen = [], set()

    def generate():
        nonlocal candidates, interpretations
        stored_literals = len(root_images) * len(root)
        if stored_literals > limits["max_placement_literals"]:
            raise ProblemLimit("max_placement_literals")
        for k in range(1, max_size + 1):
            for shape in combinations(range(len(sites)), k):
                candidates += 1
                if candidates > max_candidates:
                    raise ProblemLimit("max_candidates")
                spend(len(actions) * k)
                moved_shapes = [tuple(sorted(a[i] for i in shape)) for a in actions]
                if min(moved_shapes) != shape:
                    continue
                stabilizer = [a for a, moved in zip(actions, moved_shapes, strict=True) if moved == shape]
                sample = tuple(sorted((sites[i], 0) for i in shape))
                splits = tuple(partitions(sample))
                if not splits:
                    continue
                # itertools.product materializes each input. This prefix has
                # every outcome reachable before the remaining trial budget.
                left = max_candidates - candidates + 1
                options = [(fixed[i],) if i in fixed else range(min(site_cards[i], left)) for i in shape]
                for values in product(*options):
                    candidates += 1
                    if candidates > max_candidates:
                        raise ProblemLimit("max_candidates")
                    spend(len(stabilizer) * k)
                    indexed = tuple(zip(shape, values, strict=True))
                    if any(tuple(sorted((a[i], v) for i, v in indexed)) < indexed for a in stabilizer):
                        continue
                    event = tuple(sorted((sites[i], v) for i, v in indexed))
                    images = None
                    for blocks in splits:
                        interpretations += 1
                        if interpretations > max_interpretations:
                            raise ProblemLimit("max_interpretations")
                        row = as_row(event, blocks, ())
                        if all(map(supported, row.term)):
                            continue
                        if images is None:
                            images = orbit(indexed)
                        key = row.term, images
                        if key not in seen:
                            stored_literals += len(images) * k
                            if stored_literals > limits["max_placement_literals"]:
                                raise ProblemLimit("max_placement_literals")
                            seen.add(key)
                            rows.append(Row(event, row.term, blocks, images))

    reached = ()
    try:
        generate()
    except ProblemLimit as error:
        if not allow_truncated or str(error) == "time limit":
            raise
        reached = (str(error),)
    return CoverProblem(case, layout, sites, placements, root_row, tuple(rows), site_cards,
                        parents, direct, actions, limits["max_assignments"], limits, allow_truncated, reached)
