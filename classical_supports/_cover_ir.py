"""Indexed evaluations and their observable marginal-product interpretations."""
from __future__ import annotations



def project_blocks(placement):
    return tuple(sorted(tuple(sorted((s[0], v) for s, v in group)) for group in placement))


class Layout:
    def __init__(self, case):
        self.case = case
        ancestors = [set(group) for group in case.source_parents]
        for node in case.topological:
            for parent in case.parents[node]:
                ancestors[node].update(ancestors[parent])
        self.ancestors = tuple(tuple(sorted(group)) for group in ancestors)

    def site(self, node, world):
        return node, tuple(world[i] for i in self.ancestors[node])

    def draws(self, site):
        node, labels = site
        return frozenset(zip(self.ancestors[node], labels, strict=True))

    def parent_sites(self, site):
        node, _ = site
        draws = dict(self.draws(site))
        return tuple((p, tuple(draws[i] for i in self.ancestors[p])) for p in self.case.parents[node])

    def closure(self, sites):
        needed = set(sites)
        for node in reversed(self.case.topological):
            for site in tuple(needed):
                if site[0] == node:
                    needed.update(self.parent_sites(site))
        rank = {node: i for i, node in enumerate(self.case.topological)}
        return tuple(sorted(needed, key=lambda s: (rank[s[0]], s[1])))

    def valid_site(self, site):
        node, labels = site
        return (type(node) is int and 0 <= node < len(self.ancestors)
                and len(labels) == len(self.ancestors[node])
                and all(type(i) is int and i >= 0 for i in labels))

    def interpretations(self, event):
        """Project each indexed physical factorization to observed marginals."""
        for placement in self.placements(event):
            yield project_blocks(placement)

    def placements(self, event):
        """All observable groupings. Source-disjoint groups may also fit one original world."""
        if not event:
            yield ()
            return
        components = []
        for site, value in event:
            group = [(site, value)]
            draws = self.draws(site)
            separate = []
            for old_group, old_draws in components:
                if draws & old_draws:
                    group += old_group
                    draws = draws | old_draws
                else:
                    separate.append((old_group, old_draws))
            components = separate + [(group, draws)]
        # Every connected group must fit in a single assignment of labels to sources.
        if any(len(dict(draws)) != len(draws) for _, draws in components):
            return
        def partitions(i, blocks):
            if i == len(components):
                yield tuple(tuple(sorted(group)) for group, _ in blocks)
                return
            group, draws = components[i]
            for j, (other, other_draws) in enumerate(blocks):
                both = draws | other_draws
                if len(dict(both)) == len(both) and not {s[0] for s, _ in group} & {s[0] for s, _ in other}:
                    yield from partitions(i+1, blocks[:j] + [(group+other, both)] + blocks[j+1:])
            yield from partitions(i+1, blocks + [(group, draws)])
        yield from partitions(0, [])


def encode_site(site):
    return [site[0], list(site[1])]


def encode_event(event):
    return [[site[0], list(site[1]), value] for site, value in event]


def decode_event(encoded):
    return tuple(((node, tuple(labels)), value) for node, labels, value in encoded)


def factor_json(term):
    return [[[node, value] for node, value in factor] for factor in term]


def factor_tuple(encoded):
    return tuple(tuple(tuple(lit) for lit in factor) for factor in encoded)
