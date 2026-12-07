"""Discover and replay support-signed placement-averaged inequalities."""
from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import product
import json
from math import isfinite, prod
from time import monotonic

from ._cover_ir import decode_event, encode_event, encode_site, factor_json, factor_tuple
from ._orbit_tables import OrbitLimit, TableOrbits, _move_mask, check_time
from .probability import distribution, noisy_support, rational

_KIND = "orbit-cover"
_LIMITS = {
    "max_tables": (65_536, 262_144),
    "max_sites": (16, 20),
    "max_candidates": (20_000, 100_000),
    "max_matrix_entries": (4_000_000, 20_000_000),
    "max_symmetries": (4_096, 16_384),
}


@dataclass(frozen=True, slots=True)
class _Row:
    event: tuple
    factors: tuple
    blocks: tuple
    counts: tuple[int, ...]
    signature: tuple
    sign: int
    cost: Fraction


def _config(order, party_symmetry, limits):
    if type(order) is not int or not 1 <= order <= 8:
        raise ValueError("order must be an integer from 1 through 8")
    if type(party_symmetry) is not bool:
        raise ValueError("party_symmetry must be boolean")
    config = {"order": order, "party_symmetry": party_symmetry}
    for name, (default, maximum) in _LIMITS.items():
        supplied = limits.get(name, default)
        if type(supplied) is not int or not 1 <= supplied <= maximum:
            raise ValueError(f"{name} must be an integer from 1 through {maximum}")
        config[name] = supplied
    return config


def _law(case, noise=None, target=None):
    if noise is not None and target is not None:
        raise ValueError("provide noise or target")
    if prod(case.cards) > 1_000_000:
        raise OrbitLimit("target atom limit")
    atoms = tuple(product(*(range(card) for card in case.cards)))
    if target is None:
        return atoms, noisy_support(case, 0 if noise is None else noise)
    if isinstance(target, Mapping):
        if not target.keys() <= set(atoms):
            raise ValueError("target uses invalid encoded outcomes")
        target = tuple(target.get(atom, 0) for atom in atoms)
    return atoms, distribution(case, target)


class _Pricing:
    def __init__(self, case, orbits, law):
        self.case = case
        self.orbits = orbits
        self.law = law
        self.factor_positive = cache(self._factor_positive)
        self.factor_cost = cache(self._factor_cost)
        self.image_signature = cache(self._image_signature)
        self.signature_cost = cache(self._signature_cost)

    def _factor_positive(self, factor):
        return any(all(atom[node] == value for node, value in factor) for atom in self.case.events)

    def _factor_cost(self, factor):
        atoms, weights = self.law
        return sum((weight for atom, weight in zip(atoms, weights, strict=True)
                    if all(atom[node] == value for node, value in factor)), Fraction(0))

    def _image_signature(self, factors):
        count = Counter(
            tuple(sorted(tuple(sorted((nodes[node], value) for node, value in factor)) for factor in factors))
            for nodes in self.orbits.party_maps
        )
        return tuple(sorted(count.items()))

    def _signature_cost(self, signature):
        return sum(multiplicity * prod(map(self.factor_cost, factors)) for factors, multiplicity in signature
                   ) / len(self.orbits.party_maps)

    def row(self, event, factors, blocks, raw_counts):
        sign = 1 if all(map(self.factor_positive, factors)) else -1
        signature = self.image_signature(factors)
        return _Row(event, factors, blocks, tuple(sign * count for count in raw_counts),
                    signature, sign, sign * self.signature_cost(signature))


def _factors(groups):
    return tuple(sorted(tuple(sorted((site[0], value) for site, value in group)) for group in groups))


def _all_rows(orbits, pricing, config, deadline):
    seen = set()
    rows = []
    attempted = 0
    for mask, shape, stabilizer in orbits.shapes(deadline):
        sites = tuple(orbits.sites[i] for i in shape)
        if next(orbits.layout.interpretations(tuple((s, 0) for s in sites)), None) is None:
            continue
        radices = tuple(orbits.site_cards[i] for i in shape)
        if prod(radices) * len(orbits.values) > config["max_matrix_entries"]:
            raise OrbitLimit("shape histogram limit")
        counts = orbits.projected_counts(mask, shape)
        empty_counts = (0,) * len(orbits.values)
        shape_index = {position: i for i, position in enumerate(shape)}
        if not orbits.boolean:
            permutations = [tuple(shape_index[action[i]] for i in shape) for action in stabilizer]
        for values in product(*(range(card) for card in radices)):
            check_time(deadline)
            if orbits.boolean:
                key = sum(value << i for i, value in zip(shape, values, strict=True))
                if any(_move_mask(key, action) < key for action in stabilizer):
                    continue
            else:
                key = values
                if any(tuple(values[i] for i in permutation) < values for permutation in permutations):
                    continue
            event = tuple(zip(sites, values, strict=True))
            for groups in orbits.layout.placements(event):
                check_time(deadline)
                attempted += 1
                if attempted > config["max_candidates"]:
                    raise OrbitLimit("candidate cylinder limit")
                blocks = tuple(tuple(site for site, _ in group) for group in groups)
                row = pricing.row(event, _factors(groups), blocks, counts.get(key, empty_counts))
                equivalent = row.counts, row.sign, row.signature
                if equivalent in seen:
                    continue
                rows.append(row)
                seen.add(equivalent)
                if len(rows) * len(orbits.values) > config["max_matrix_entries"]:
                    raise OrbitLimit("incidence matrix limit")
    return tuple(rows)


def _inequality(orbits, active):
    combined = Counter()
    for row, weight in active:
        for factors, multiplicity in row.signature:
            combined[factors] += row.sign * weight * multiplicity / len(orbits.party_maps)
    return {
        side: [[str(abs(coefficient)), factor_json(factors)]
               for factors, coefficient in sorted(combined.items()) if sign * coefficient > 0]
        for side, sign in (("lhs", 1), ("rhs", -1))
    }


def _primal_stats(orbits, active):
    gap = sum((row.cost * weight for row, weight in active), Fraction(0))
    slack = min((
        -sum((row.counts[i] * weight for row, weight in active), Fraction(0)) / len(values)
        for i, values in enumerate(orbits.values)
    ), default=Fraction(0))
    return gap, slack


def _matches_distribution(orbits, rows, prices, deadline):
    if sum(len(orbits.values[i]) * price for i, price in prices) != 1:
        return False
    for row in rows:
        check_time(deadline)
        if sum(row.counts[i] * price for i, price in prices) != row.cost:
            return False
    return True


def discover_orbit_cover(
    case, *, order=2, noise=None, target=None, party_symmetry=True,
    max_tables=65_536, max_sites=16, max_candidates=20_000, max_matrix_entries=4_000_000,
    max_symmetries=4_096, time_limit=None,
):
    """Find a certified signed unit-budget witness with optional SciPy discovery.

    `noise` mixes the uniform law on the support with white noise. Alternatively,
    give `target` as exact masses in Cartesian outcome order or an encoded-event
    mapping. Costs for party-averaged rows are averaged on the supplied law.
    """
    from ._orbit_lp import exact_optimum

    config = _config(order, party_symmetry, {
        "max_tables": max_tables, "max_sites": max_sites, "max_candidates": max_candidates,
        "max_matrix_entries": max_matrix_entries, "max_symmetries": max_symmetries,
    })
    if time_limit is not None and (not isfinite(time_limit) or time_limit < 0):
        raise ValueError("time_limit must be finite and nonnegative")
    deadline = None if time_limit is None else monotonic() + time_limit
    envelope = {"kind": _KIND, "version": 1, "case": case.fingerprint, "scope": config}
    try:
        check_time(deadline)
        law = _law(case, noise, target)
        orbits = TableOrbits(case, config, deadline)
        rows = _all_rows(orbits, _Pricing(case, orbits, law), config, deadline)
        primal, dual = exact_optimum(rows, tuple(map(len, orbits.values)), deadline)
        check_time(deadline)
        active = [(rows[j], weight) for j, weight in primal if weight]
        gap, slack = _primal_stats(orbits, active)
        if gap <= 0 and dual is None:
            raise OrbitLimit("no positive exact gap or exact optimality proof recovered")
        matching = dual is not None and gap == 0 and _matches_distribution(orbits, rows, dual[1], deadline)
    except (OrbitLimit, ImportError) as error:
        return envelope | {"status": "unknown", "reason": str(error)}
    budget = None
    if dual is not None:
        optimum, prices = dual
        budget = {
            "value": str(optimum),
            "prices": [[orbits.representatives[i], str(price)] for i, price in prices],
            "matching_distribution": matching,
            "matching_scope": "averaged_observable_rows" if matching else None,
        }
    return envelope | {
        "status": "certified" if gap > 0 else "no_violation",
        "target": list(map(str, law[1])),
        "optimal": dual is not None,
        "gap": str(gap),
        "minimum_slack": str(slack),
        "counts": {"tables": orbits.table_count, "table_orbits": len(orbits.values),
                   "permutations": orbits.group_size, "candidates": len(rows) if dual is not None else None},
        "terms": [{"event": encode_event(row.event), "factors": factor_json(row.factors),
                   "blocks": [[encode_site(site) for site in group] for group in row.blocks], "weight": str(weight)}
                  for row, weight in active],
        "inequality": _inequality(orbits, active),
        "dual": budget,
    }


def _parse_active(cert, orbits, pricing, deadline):
    seen = set()
    active = []
    for record in cert["terms"]:
        check_time(deadline)
        if not isinstance(record["event"], list) or len(record["event"]) > len(orbits.sites):
            raise ValueError("invalid cylinder length")
        for node, labels, _ in record["event"]:
            if (type(node) is not int or not 0 <= node < len(orbits.case.cards) or not isinstance(labels, list)
                    or len(labels) != len(orbits.layout.ancestors[node])):
                raise ValueError("invalid cylinder site")
        event = decode_event(record["event"])
        if (not event or event != tuple(sorted(event)) or len({site for site, _ in event}) != len(event)
                or any(not orbits.layout.valid_site(site) or site not in orbits.site_index
                       or type(value) is not int or not 0 <= value < orbits.site_cards[orbits.site_index[site]]
                       for site, value in event)):
            raise ValueError("invalid cylinder")
        if (not isinstance(record["factors"], list) or len(record["factors"]) > len(event)
                or any(not isinstance(factor, list) or len(factor) > len(event) for factor in record["factors"])):
            raise ValueError("invalid observable factorization")
        factors = factor_tuple(record["factors"])
        blocks = record["blocks"]
        if not isinstance(blocks, list) or not 0 < len(blocks) <= len(event):
            raise ValueError("invalid factor partition length")
        used_sites, used_draws, groups = set(), set(), []
        values = dict(event)
        for block in blocks:
            if not isinstance(block, list) or not 0 < len(block) <= len(event):
                raise ValueError("invalid block length")
            group = []
            for node, labels in block:
                if (type(node) is not int or not 0 <= node < len(orbits.case.cards) or not isinstance(labels, list)
                        or len(labels) != len(orbits.layout.ancestors[node])):
                    raise ValueError("invalid block site")
                site = node, tuple(labels)
                if not orbits.layout.valid_site(site) or site not in values or site in used_sites:
                    raise ValueError("blocks must partition the cylinder")
                used_sites.add(site)
                group.append((site, values[site]))
            draws = set().union(*(orbits.layout.draws(site) for site, _ in group))
            if (len({site[0] for site, _ in group}) != len(group)
                    or len(dict(draws)) != len(draws) or used_draws.intersection(draws)):
                raise ValueError("blocks must be injectable and use disjoint source draws")
            used_draws.update(draws)
            groups.append(group)
        if (len(used_sites) != len(event) or _factors(groups) != factors
                or any(type(index) is not int for factor in factors for pair in factor for index in pair)
                or (event, factors) in seen):
            raise ValueError("invalid or repeated observable interpretation")
        seen.add((event, factors))
        weight = rational(record["weight"])
        if weight <= 0:
            raise ValueError("expected positive active weights")
        active.append((pricing.row(event, factors, (), orbits.cylinder_counts(event)), weight))
    if sum(weight for _, weight in active) > 1:
        raise ValueError("coefficient budget exceeded")
    return active


def _verify_dual(cert, orbits, pricing, config, gap, deadline):
    evidence = cert["dual"]
    if rational(evidence["value"]) != gap:
        return False
    lookup = {rep: i for i, rep in enumerate(orbits.representatives)}
    prices = {}
    for rep, value in evidence["prices"]:
        if type(rep) is not int or rep not in lookup or lookup[rep] in prices or rational(value) <= 0:
            return False
        prices[lookup[rep]] = rational(value)
    rows = _all_rows(orbits, pricing, config, deadline)
    matching = gap == 0 and _matches_distribution(orbits, rows, prices.items(), deadline)
    if (len(rows) != cert["counts"]["candidates"] or gap < 0
            or evidence["matching_distribution"] is not matching
            or evidence["matching_scope"] != ("averaged_observable_rows" if matching else None)):
        return False
    for row in rows:
        check_time(deadline)
        if gap + sum(row.counts[i] * price for i, price in prices.items()) < row.cost:
            return False
    return True


def verify_orbit_cover(case, cert, *, time_limit=None, limits=None):
    """Check the polynomial and its pointwise proof using only the standard library."""
    try:
        if time_limit is not None and (not isfinite(time_limit) or time_limit < 0):
            return False
        deadline = None if time_limit is None else monotonic() + time_limit
        check_time(deadline)
        if (cert["kind"] != _KIND or type(cert["version"]) is not int or cert["version"] != 1
                or cert["case"] != case.fingerprint or cert["status"] not in ("certified", "no_violation")
                or type(cert["optimal"]) is not bool):
            return False
        config = _config(cert["scope"]["order"], cert["scope"]["party_symmetry"], cert["scope"])
        if config != cert["scope"]:
            return False
        if limits is not None:
            if not isinstance(limits, Mapping) or not limits.keys() <= _LIMITS.keys():
                return False
            caps = _config(config["order"], config["party_symmetry"], limits)
            config |= {name: min(config[name], caps[name]) for name in limits}
        counts = cert["counts"]
        if any(type(counts[name]) is not int or counts[name] < 1 for name in
               ("tables", "table_orbits", "permutations")):
            return False
        if (counts["tables"] > config["max_tables"] or counts["table_orbits"] > counts["tables"]
                or counts["permutations"] > config["max_symmetries"] or not isinstance(cert["terms"], list)
                or len(cert["terms"]) > config["max_candidates"]
                or len(cert["terms"]) * counts["table_orbits"] > config["max_matrix_entries"]):
            return False
        if cert["optimal"]:
            if (type(counts["candidates"]) is not int or not 0 <= counts["candidates"] <= config["max_candidates"]
                    or not isinstance(cert["dual"], dict) or not isinstance(cert["dual"]["prices"], list)
                    or len(cert["dual"]["prices"]) > counts["table_orbits"]):
                return False
        elif cert["dual"] is not None or counts["candidates"] is not None:
            return False
        orbits = TableOrbits(case, config, deadline)
        if (counts["tables"], counts["table_orbits"], counts["permutations"]) != (
            orbits.table_count, len(orbits.values), orbits.group_size
        ):
            return False
        pricing = _Pricing(case, orbits, _law(case, target=cert["target"]))
        active = _parse_active(cert, orbits, pricing, deadline)
        gap, slack = _primal_stats(orbits, active)
        if (gap != rational(cert["gap"]) or slack != rational(cert["minimum_slack"])
                or slack < 0 or (cert["status"] == "certified") != (gap > 0)
                or json.dumps(_inequality(orbits, active), sort_keys=True)
                != json.dumps(cert["inequality"], sort_keys=True)):
            return False
        if cert["optimal"]:
            verified = _verify_dual(cert, orbits, pricing, config, gap, deadline)
            check_time(deadline)
            return verified
        check_time(deadline)
        return gap > 0 and cert["dual"] is None
    except (ValueError, TypeError, KeyError, IndexError, ZeroDivisionError, OverflowError, RecursionError, OrbitLimit):
        return False
