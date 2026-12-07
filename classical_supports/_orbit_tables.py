"""Finite response tables and exact actions of source and party permutations."""
from __future__ import annotations

from collections import defaultdict
from itertools import permutations, product
from math import factorial, prod
from time import monotonic

from ._cover_ir import Layout


class OrbitLimit(RuntimeError):
    """Exhaustive orbit enumeration would exceed its configured budget."""


def check_time(deadline):
    if deadline is not None and monotonic() >= deadline:
        raise OrbitLimit("time limit")


def party_actions(case, enabled, limit, deadline):
    identity = tuple(range(len(case.variables))), tuple(range(len(case.sources)))
    if not enabled:
        return [identity]
    classes = defaultdict(list)
    arrows = {(parent, node) for node, group in enumerate(case.parents) for parent in group}
    for node, card in enumerate(case.cards):
        signature = (card, len(case.parents[node]), sum(a == node for a, _ in arrows),
                     tuple(sorted(len(case.source_children[s]) for s in case.source_parents[node])))
        classes[signature].append(node)
    if prod(factorial(len(group)) for group in classes.values()) > limit:
        raise OrbitLimit("party permutation search limit")
    source_groups = defaultdict(list)
    for source, children in enumerate(case.source_children):
        source_groups[children].append(source)
    support = set(case.events)
    result = []
    for choices in product(*(permutations(group) for group in classes.values())):
        check_time(deadline)
        mapping = [0] * len(case.variables)
        for group, images in zip(classes.values(), choices, strict=True):
            for node, image in zip(group, images, strict=True):
                mapping[node] = image
        if {(mapping[a], mapping[b]) for a, b in arrows} != arrows:
            continue
        source_map = [0] * len(case.sources)
        for children, sources in source_groups.items():
            peers = source_groups.get(tuple(sorted(mapping[node] for node in children)), ())
            if len(peers) != len(sources):
                break
            for source, image in zip(sources, peers, strict=True):
                source_map[source] = image
        else:
            inverse = sorted(range(len(mapping)), key=mapping.__getitem__)
            if all(tuple(event[node] for node in inverse) in support for event in support):
                result.append((tuple(mapping), tuple(source_map)))
    return result


def _strides(radices):
    result = []
    size = 1
    for card in reversed(radices):
        result.append(size)
        size *= card
    return tuple(reversed(result))


def _index(values, strides):
    return sum(value * stride for value, stride in zip(values, strides, strict=True))


def _move_mask(mask, action):
    moved = 0
    while mask:
        bit = mask & -mask
        moved |= 1 << action[bit.bit_length() - 1]
        mask -= bit
    return moved


class TableOrbits:
    def __init__(self, case, config, deadline):
        self.case = case
        self.layout = Layout(case)
        order = config["order"]
        if sum(order ** len(roots) for roots in self.layout.ancestors) > config["max_sites"]:
            raise OrbitLimit("evaluation site limit")
        self.sites = tuple(
            (node, labels)
            for node, roots in enumerate(self.layout.ancestors)
            for labels in product(range(order), repeat=len(roots))
        )
        self.site_index = {site: i for i, site in enumerate(self.sites)}
        self.site_cards = tuple(case.cards[node] for node, _ in self.sites)
        self.boolean = max(case.cards) <= 2

        widths = tuple(prod(case.cards[p] for p in case.parents[node]) * order ** len(roots)
                       for node, roots in enumerate(case.source_parents))
        count = 1
        for card, width in zip(case.cards, widths, strict=True):
            if card > 1:
                if width >= config["max_tables"].bit_length() or count * card ** width > config["max_tables"]:
                    raise OrbitLimit("response table limit")
                count *= card ** width
        self.table_count = count
        self.slots = tuple(
            (node, source_labels, parent_values)
            for node, card in enumerate(case.cards) if card > 1
            for source_labels in product(range(order), repeat=len(case.source_parents[node]))
            for parent_values in product(*(range(case.cards[p]) for p in case.parents[node]))
        )
        slots = {slot: i for i, slot in enumerate(self.slots)}
        radices = tuple(case.cards[node] for node, _, _ in self.slots)
        self.strides = _strides(radices)
        source_group = factorial(order) ** len(case.sources)
        if source_group > config["max_symmetries"]:
            raise OrbitLimit("source permutation limit")
        parties = party_actions(case, config["party_symmetry"], config["max_symmetries"], deadline)
        if not parties or len(parties) * source_group > config["max_symmetries"]:
            raise OrbitLimit("combined permutation limit")
        self.party_maps = tuple(nodes for nodes, _ in parties)
        slot_actions, site_actions = set(), set()
        for nodes, sources in parties:
            for labels in product(permutations(range(order)), repeat=len(case.sources)):
                check_time(deadline)

                def move_sources(target_roots, roots, copies):
                    remapped = {sources[s]: labels[s][v] for s, v in zip(roots, copies, strict=True)}
                    return tuple(remapped[s] for s in target_roots)

                slot_action = []
                for node, roots, values in self.slots:
                    new_node = nodes[node]
                    copies = move_sources(case.source_parents[new_node], case.source_parents[node], roots)
                    parent_values = dict(zip((nodes[p] for p in case.parents[node]), values, strict=True))
                    target = slots[new_node, copies, tuple(parent_values[p] for p in case.parents[new_node])]
                    slot_action.append(self.strides[target])
                slot_actions.add(tuple(slot_action))
                site_actions.add(tuple(
                    self.site_index[nodes[node], move_sources(
                        self.layout.ancestors[nodes[node]], self.layout.ancestors[node], copies)]
                    for node, copies in self.sites
                ))
        self.site_actions = tuple(sorted(site_actions))

        routes = []
        by_node = defaultdict(list)
        for site, position in self.site_index.items():
            by_node[site[0]].append((site, position))
        for node in case.topological:
            parents = case.parents[node]
            strides = _strides(tuple(case.cards[p] for p in parents))
            for site, position in by_node[node]:
                if case.cards[node] == 1:
                    continue
                ancestors = dict(self.layout.draws(site))
                copies = tuple(ancestors[s] for s in case.source_parents[node])
                parent_sites = tuple(self.site_index[p] for p in self.layout.parent_sites(site))
                routes.append((position, parent_sites, strides, slots[node, copies, (0,) * len(parents)]))

        def observed(response):
            values = [0] * len(self.sites)
            for i, parents, strides, start in routes:
                offset = sum(values[p] * stride for p, stride in zip(parents, strides, strict=True))
                values[i] = response[start + offset]
            if self.boolean:
                return sum(value << i for i, value in enumerate(values))
            return tuple(values)

        tables = tuple(product(*(range(card) for card in radices)))
        unseen = bytearray(b"\x01") * count
        self.representatives = []
        self.values = []
        for index, table in enumerate(tables):
            if not unseen[index]:
                continue
            check_time(deadline)
            orbit = sorted({_index(table, action) for action in slot_actions})
            self.representatives.append(index)
            self.values.append(tuple(observed(tables[i]) for i in orbit))
            for i in orbit:
                unseen[i] = 0
        self.group_size = len(parties) * source_group

    def shapes(self, deadline):
        unseen = bytearray(b"\x01") * (1 << len(self.sites))
        for mask in range(1, len(unseen)):
            if not unseen[mask]:
                continue
            check_time(deadline)
            stabilizer = []
            for action in self.site_actions:
                moved = _move_mask(mask, action)
                unseen[moved] = 0
                if moved == mask:
                    stabilizer.append(action)
            shape = tuple(i for i in range(len(self.sites)) if mask & (1 << i))
            yield mask, shape, stabilizer

    def projected_counts(self, mask, shape):
        """Transpose each shape's pattern histograms into table-orbit columns."""
        counts = defaultdict(lambda: [0] * len(self.values))
        if self.boolean:
            for orbit, rows in enumerate(self.values):
                for row in rows:
                    counts[row & mask][orbit] += 1
        else:
            for orbit, rows in enumerate(self.values):
                for row in rows:
                    counts[tuple(row[i] for i in shape)][orbit] += 1
        return counts

    def cylinder_counts(self, event):
        indexed = [(self.site_index[site], value) for site, value in event]
        if self.boolean:
            mask = sum(1 << i for i, _ in indexed)
            ones = sum(value << i for i, value in indexed)
            return tuple(sum(row & mask == ones for row in rows) for rows in self.values)
        return tuple(sum(all(row[i] == value for i, value in indexed) for row in rows)
                     for rows in self.values)
