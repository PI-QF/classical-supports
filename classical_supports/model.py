"""Versioned inputs for classical support realizability on named graphs."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from hashlib import sha256
from heapq import heapify, heappop, heappush
import json
from typing import Any


def _object(
    value: object, keys: set[str], path: str, *, optional: tuple[str, ...] = (),
) -> dict[str, Any]:
    if not isinstance(value, dict) or any(not isinstance(key, str) for key in value):
        raise ValueError(f"{path} must be an object with string keys")
    missing = keys - value.keys()
    extra = value.keys() - keys - set(optional)
    if missing:
        raise ValueError(f"{path} is missing {', '.join(sorted(missing))}")
    if extra:
        raise ValueError(f"{path} has unknown fields: {', '.join(sorted(extra))}")
    return value


def _array(value: object, path: str) -> list[Any]:
    if not isinstance(value, list):
        raise ValueError(f"{path} must be an array")
    return value


def _name(value: object, path: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{path} must be a nonempty string")
    return value


def _names(value: object, path: str, *, nonempty: bool = False) -> tuple[str, ...]:
    names = tuple(_name(item, f"{path}[{i}]") for i, item in enumerate(_array(value, path)))
    if nonempty and not names:
        raise ValueError(f"{path} must have at least one entry")
    if len(set(names)) != len(names):
        raise ValueError(f"{path} contains duplicate names")
    return names


def _indices(names: tuple[str, ...], index: dict[str, int], path: str) -> tuple[int, ...]:
    for name in names:
        if name not in index:
            raise ValueError(f"{path} refers to unknown observed node {name!r}")
    return tuple(index[name] for name in names)


def _sequence(value: object, path: str) -> list[Any]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        raise ValueError(f"{path} must be a sequence")
    return list(value)


def _observed_names(observed: Sequence[str] | Mapping[str, Sequence[str]]) -> tuple[str, ...]:
    values = list(observed) if isinstance(observed, Mapping) else _sequence(observed, "observed")
    return _names(values, "observed", nonempty=True)


def _named_parents(names: tuple[str, ...], arrows: Iterable[Sequence[str]]) -> tuple[tuple[int, ...], ...]:
    if not isinstance(arrows, Iterable) or isinstance(arrows, (str, bytes, bytearray, Mapping)):
        raise ValueError("arrows must be an iterable of ordered pairs")
    index = {name: i for i, name in enumerate(names)}
    parents: list[set[int]] = [set() for _ in names]
    for i, edge in enumerate(arrows):
        path = f"arrows[{i}]"
        pair = _sequence(edge, path)
        if len(pair) != 2:
            raise ValueError(f"{path} must give one parent and one child")
        parent, child = (_name(value, f"{path}[{j}]") for j, value in enumerate(pair))
        if parent not in index or child not in index:
            raise ValueError(f"{path} refers to an unknown node: {parent!r} -> {child!r}")
        if index[parent] in parents[index[child]]:
            raise ValueError(f"{path} repeats the arrow {parent!r} -> {child!r}")
        parents[index[child]].add(index[parent])
    return tuple(tuple(sorted(group)) for group in parents)


def _children(parents: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    children: list[list[int]] = [[] for _ in parents]
    for child, group in enumerate(parents):
        for parent in group:
            children[parent].append(child)
    return tuple(tuple(group) for group in children)


def _topological(parents: tuple[tuple[int, ...], ...]) -> tuple[int, ...]:
    children = _children(parents)
    remaining = [len(group) for group in parents]
    ready = [node for node, degree in enumerate(remaining) if degree == 0]
    heapify(ready)
    result = []
    while ready:
        node = heappop(ready)
        result.append(node)
        for child in children[node]:
            remaining[child] -= 1
            if remaining[child] == 0:
                heappush(ready, child)
    if len(result) != len(parents):
        raise ValueError("graph contains a directed cycle")
    return tuple(result)


def _districts(
    source_parents: tuple[tuple[int, ...], ...],
    source_children: tuple[tuple[int, ...], ...],
) -> tuple[tuple[int, ...], ...]:
    """Connected observed components under shared source incidence."""
    seen_nodes: set[int] = set()
    seen_sources: set[int] = set()
    result = []
    for start in range(len(source_parents)):
        if start in seen_nodes:
            continue
        component = [start]
        seen_nodes.add(start)
        for node in component:
            for source in source_parents[node]:
                if source in seen_sources:
                    continue
                seen_sources.add(source)
                for child in source_children[source]:
                    if child not in seen_nodes:
                        component.append(child)
                        seen_nodes.add(child)
        result.append(tuple(sorted(component)))
    return tuple(result)


def _read_support(
    value: object, variables: tuple[str, ...], labels: tuple[tuple[str, ...], ...] | None,
) -> tuple[tuple[int, ...], tuple[tuple[int, ...], ...]]:
    support = _object(
        value, {"order", "events"}, "support", optional=("cardinalities",) if labels is None else (),
    )
    order = _names(support["order"], "support.order")
    if set(order) != set(variables):
        raise ValueError("support.order must list every observed node exactly once")
    index = {name: i for i, name in enumerate(order)}
    positions = tuple(index[name] for name in variables)
    codes = None if labels is None else tuple(
        {value: j for j, value in enumerate(alphabet)} for alphabet in labels
    )
    events: set[tuple[int, ...]] = set()
    inferred = [1] * len(variables)
    for i, value in enumerate(_array(support["events"], "support.events")):
        path = f"support.events[{i}]"
        row = _array(value, path)
        if len(row) != len(variables):
            raise ValueError(f"{path} must give one outcome per node in support.order")
        encoded = []
        for j, position in enumerate(positions):
            outcome = row[position]
            if codes is None:
                if type(outcome) is not int or outcome < 0:
                    raise ValueError(f"{path}[{position}] must be a nonnegative integer outcome")
                encoded.append(outcome)
                inferred[j] = max(inferred[j], outcome + 1)
            else:
                name = _name(outcome, f"{path}[{position}]")
                if name not in codes[j]:
                    raise ValueError(f"{path} gives unknown outcome {name!r} for {variables[j]!r}")
                encoded.append(codes[j][name])
        event = tuple(encoded)
        if event in events:
            raise ValueError(f"{path} duplicates a support event")
        events.add(event)
    if not events:
        raise ValueError("support.events must contain at least one event")

    if labels is not None:
        cards = tuple(map(len, labels))
    elif "cardinalities" not in support:
        cards = tuple(inferred)
    else:
        supplied = _array(support["cardinalities"], "support.cardinalities")
        if len(supplied) != len(order):
            raise ValueError("support.cardinalities must give one size per node in support.order")
        for i, size in enumerate(supplied):
            if type(size) is not int or size < 1:
                raise ValueError(f"support.cardinalities[{i}] must be a positive integer")
        cards = tuple(supplied[position] for position in positions)
        for name, size, minimum in zip(variables, cards, inferred, strict=True):
            if size < minimum:
                raise ValueError(f"support.cardinalities is too small for the support of {name!r}")
    return cards, tuple(sorted(events))


def _fingerprint(data: dict[str, Any]) -> str:
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode("ascii")
    return sha256(payload).hexdigest()


@dataclass(frozen=True, slots=True)
class Case:
    """A validated named graph and its encoded finite support.

    Use :meth:`from_dict` or :meth:`from_json` to construct a case.
    Node indices follow graph declaration order. Source indices follow explicit
    source declaration order and then generated private roots. Outcomes keep
    their numeric indices, including gaps between observed levels.
    """

    variables: tuple[str, ...]
    cards: tuple[int, ...]
    parents: tuple[tuple[int, ...], ...]
    source_parents: tuple[tuple[int, ...], ...]
    sources: tuple[str, ...]
    topological: tuple[int, ...]
    events: tuple[tuple[int, ...], ...]
    districts: tuple[tuple[int, ...], ...]
    source_children: tuple[tuple[int, ...], ...]
    explicit_source_count: int
    _legacy_labels: tuple[tuple[str, ...], ...] | None = field(default=None, compare=False, repr=False)

    @classmethod
    def from_dict(cls, data: object) -> Case:
        """Read numeric version 2 or import a version 1 named case."""
        root = _object(data, {"version", "graph", "support"}, "case")
        version = root["version"]
        if type(version) is not int or version not in (1, 2):
            raise ValueError("case.version must be the integer 1 or 2")
        graph = _object(root["graph"], {"observed", "sources"}, "graph")
        variable_names = []
        alphabets = []
        parent_names = []
        declared_ids: set[str] = set()
        observed_fields = {"id", "parents"} if version == 2 else {"id", "outcomes", "parents"}
        for i, value in enumerate(_array(graph["observed"], "graph.observed")):
            path = f"graph.observed[{i}]"
            node = _object(value, observed_fields, path)
            name = _name(node["id"], f"{path}.id")
            if name in declared_ids:
                raise ValueError(f"duplicate graph id {name!r}")
            declared_ids.add(name)
            variable_names.append(name)
            if version == 1:
                alphabets.append(_names(node["outcomes"], f"{path}.outcomes", nonempty=True))
            parent_names.append(_names(node["parents"], f"{path}.parents"))
        if not variable_names:
            raise ValueError("graph.observed must have at least one node")
        variables = tuple(variable_names)
        variable_index = {name: i for i, name in enumerate(variables)}
        parents = tuple(
            tuple(sorted(_indices(group, variable_index, f"graph.observed[{i}].parents")))
            for i, group in enumerate(parent_names)
        )
        topological = _topological(parents)

        sources = []
        children = []
        source_parents: list[list[int]] = [[] for _ in variables]
        for i, value in enumerate(_array(graph["sources"], "graph.sources")):
            path = f"graph.sources[{i}]"
            source = _object(value, {"id", "children"}, path)
            name = _name(source["id"], f"{path}.id")
            if name in declared_ids:
                raise ValueError(f"duplicate graph id {name!r}")
            declared_ids.add(name)
            sources.append(name)
            group = _names(source["children"], f"{path}.children", nonempty=True)
            indexed = tuple(sorted(_indices(group, variable_index, f"{path}.children")))
            children.append(indexed)
            for node in indexed:
                source_parents[node].append(i)
        explicit_source_count = len(sources)
        for node, group in enumerate(source_parents):
            if group:
                continue
            stem = f"@private:{variables[node]}"
            name = stem
            suffix = 1
            while name in declared_ids:
                name = f"{stem}:{suffix}"
                suffix += 1
            declared_ids.add(name)
            group.append(len(sources))
            sources.append(name)
            children.append((node,))
        source_parent_tuples = tuple(tuple(group) for group in source_parents)
        source_children = tuple(children)

        labels = tuple(alphabets) if version == 1 else None
        cards, events = _read_support(root["support"], variables, labels)
        return cls(
            variables=variables,
            cards=cards,
            parents=parents,
            source_parents=source_parent_tuples,
            sources=tuple(sources),
            topological=topological,
            events=events,
            districts=_districts(source_parent_tuples, source_children),
            source_children=source_children,
            explicit_source_count=explicit_source_count,
            _legacy_labels=labels,
        )

    @classmethod
    def from_json(cls, text: str | bytes) -> Case:
        """Load a JSON case and reject repeated keys before interpreting fields."""
        def unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
            result: dict[str, Any] = {}
            for key, value in pairs:
                if key in result:
                    raise ValueError(f"duplicate JSON key {key!r}")
                result[key] = value
            return result

        return cls.from_dict(json.loads(text, object_pairs_hook=unique_object))

    @classmethod
    def from_graph(
        cls,
        observed: Sequence[str] | Mapping[str, Sequence[str]],
        *,
        events: Iterable[Sequence[int]] | Iterable[Sequence[str]],
        arrows: Iterable[Sequence[str]] = (),
        sources: Mapping[str, Sequence[str]] | None = None,
        order: Sequence[str] | None = None,
        cardinalities: Sequence[int] | None = None,
    ) -> Case:
        """Construct a numeric case from ordered IDs, arrows, roots and support.

        The legacy mapping of IDs to string alphabets imports a version 1 case.
        """
        if sources is None:
            sources = {}
        if not isinstance(sources, Mapping):
            raise ValueError("sources must map root IDs to their children")
        if not isinstance(events, Iterable) or isinstance(events, (str, bytes, bytearray, Mapping)):
            raise ValueError("events must be an iterable of outcome sequences")
        names = _observed_names(observed)
        parents = _named_parents(names, arrows)
        nodes: list[dict[str, Any]] = [
            {"id": name, "parents": [names[parent] for parent in group]}
            for name, group in zip(names, parents, strict=True)
        ]
        support: dict[str, Any] = {
            "order": list(names) if order is None else _sequence(order, "order"),
            "events": [_sequence(row, f"events[{i}]") for i, row in enumerate(events)],
        }
        if cardinalities is not None:
            support["cardinalities"] = _sequence(cardinalities, "cardinalities")
        if isinstance(observed, Mapping):
            if cardinalities is not None:
                raise ValueError("cardinalities cannot also be supplied with named alphabets")
            for name, node in zip(names, nodes, strict=True):
                node["outcomes"] = _sequence(observed[name], f"outcomes for {name!r}")
            version = 1
        else:
            version = 2
        return cls.from_dict({
            "version": version,
            "graph": {
                "observed": nodes,
                "sources": [
                    {"id": name, "children": _sequence(group, f"children for {name!r}")}
                    for name, group in sources.items()
                ],
            },
            "support": support,
        })

    def to_dict(self) -> dict[str, Any]:
        """Serialize canonical numeric version 2 in the internal observed order."""
        return {
            "version": 2,
            "graph": {
                "observed": [
                    {
                        "id": name,
                        "parents": [self.variables[parent] for parent in group],
                    }
                    for name, group in zip(self.variables, self.parents, strict=True)
                ],
                "sources": [
                    {"id": self.sources[i], "children": [self.variables[child] for child in self.source_children[i]]}
                    for i in range(self.explicit_source_count)
                ],
            },
            "support": {
                "order": list(self.variables),
                "cardinalities": list(self.cards),
                "events": [list(event) for event in self.events],
            },
        }

    @property
    def alphabets(self) -> tuple[tuple[str, ...], ...]:
        """String outcomes for older Python callers. Use cards for numeric cases."""
        if self._legacy_labels is not None:
            return self._legacy_labels
        return tuple(tuple(map(str, range(card))) for card in self.cards)

    @property
    def fingerprint(self) -> str:
        """SHA-256 of the canonical JSON bytes."""
        return _fingerprint(self.to_dict())

    def matches_fingerprint(self, value: object) -> bool:
        """Accept the canonical case hash or a compatible legacy case hash."""
        if type(value) is not str or len(value) != 64:
            return False
        return value == self.fingerprint or value == self._legacy_fingerprint()

    def outcomes_for_fingerprint(self, fingerprint: str, node: int) -> range | tuple[str, ...]:
        """Interpret a proof's split labels under its bound case format."""
        if type(node) is not int or not 0 <= node < len(self.cards):
            raise ValueError("invalid observed node index")
        if fingerprint == self.fingerprint:
            return range(self.cards[node])
        if type(fingerprint) is str and len(fingerprint) == 64 and fingerprint == self._legacy_fingerprint():
            return self.alphabets[node]
        raise ValueError("fingerprint does not match this case")

    def _legacy_fingerprint(self) -> str | None:
        # A numeric case may declare a large number of unused outcomes. There
        # is no need to expand its levels to match arbitrary foreign hashes.
        if self._legacy_labels is None and sum(self.cards) > 4_096:
            return None
        labels = self.alphabets
        data = self.to_dict()
        data["version"] = 1
        for node, alphabet in zip(data["graph"]["observed"], labels, strict=True):
            node["outcomes"] = list(alphabet)
        support = data["support"]
        del support["cardinalities"]
        support["events"] = [
            [alphabet[outcome] for alphabet, outcome in zip(labels, event, strict=True)]
            for event in self.events
        ]
        return _fingerprint(data)
