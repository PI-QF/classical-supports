"""Versioned inputs for classical support realizability on named graphs."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from hashlib import sha256
from heapq import heapify, heappop, heappush
import json
from typing import Any


def _object(value: object, keys: set[str], path: str) -> dict[str, Any]:
    if not isinstance(value, dict) or any(not isinstance(key, str) for key in value):
        raise ValueError(f"{path} must be an object with string keys")
    missing = keys - value.keys()
    extra = value.keys() - keys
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


@dataclass(frozen=True, slots=True)
class Case:
    """A validated named graph and its encoded finite support.

    Use :meth:`from_dict` or :meth:`from_json` to construct a case.
    Node and outcome indices follow graph declaration order. Source indices
    follow explicit source declaration order and then generated private roots.
    """

    variables: tuple[str, ...]
    alphabets: tuple[tuple[str, ...], ...]
    cards: tuple[int, ...]
    parents: tuple[tuple[int, ...], ...]
    source_parents: tuple[tuple[int, ...], ...]
    sources: tuple[str, ...]
    topological: tuple[int, ...]
    events: tuple[tuple[int, ...], ...]
    districts: tuple[tuple[int, ...], ...]
    source_children: tuple[tuple[int, ...], ...]
    explicit_source_count: int

    @classmethod
    def from_dict(cls, data: object) -> Case:
        """Validate a version 1 case and normalize the ordering of its support."""
        root = _object(data, {"version", "graph", "support"}, "case")
        if type(root["version"]) is not int or root["version"] != 1:
            raise ValueError("case.version must be the integer 1")
        graph = _object(root["graph"], {"observed", "sources"}, "graph")
        variables = []
        alphabets = []
        parent_names = []
        declared_ids: set[str] = set()
        for i, value in enumerate(_array(graph["observed"], "graph.observed")):
            path = f"graph.observed[{i}]"
            node = _object(value, {"id", "outcomes", "parents"}, path)
            name = _name(node["id"], f"{path}.id")
            if name in declared_ids:
                raise ValueError(f"duplicate graph id {name!r}")
            declared_ids.add(name)
            variables.append(name)
            alphabets.append(_names(node["outcomes"], f"{path}.outcomes", nonempty=True))
            parent_names.append(_names(node["parents"], f"{path}.parents"))
        if not variables:
            raise ValueError("graph.observed must have at least one node")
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

        support = _object(root["support"], {"order", "events"}, "support")
        order = _names(support["order"], "support.order")
        if len(order) != len(variables) or set(order) != variable_index.keys():
            raise ValueError("support.order must list every observed node exactly once")
        positions = {name: i for i, name in enumerate(order)}
        outcome_indices = [{value: j for j, value in enumerate(alphabet)} for alphabet in alphabets]
        events: set[tuple[int, ...]] = set()
        for i, value in enumerate(_array(support["events"], "support.events")):
            path = f"support.events[{i}]"
            row = _array(value, path)
            if len(row) != len(variables):
                raise ValueError(f"{path} must give one outcome per node in support.order")
            encoded = []
            for name, values in zip(variables, outcome_indices, strict=True):
                position = positions[name]
                outcome = _name(row[position], f"{path}[{position}]")
                if outcome not in values:
                    raise ValueError(f"{path} gives unknown outcome {outcome!r} for {name!r}")
                encoded.append(values[outcome])
            event = tuple(encoded)
            if event in events:
                raise ValueError(f"{path} duplicates a support event")
            events.add(event)
        if not events:
            raise ValueError("support.events must contain at least one event")
        return cls(
            variables=tuple(variables),
            alphabets=tuple(alphabets),
            cards=tuple(map(len, alphabets)),
            parents=parents,
            source_parents=source_parent_tuples,
            sources=tuple(sources),
            topological=topological,
            events=tuple(sorted(events)),
            districts=_districts(source_parent_tuples, source_children),
            source_children=source_children,
            explicit_source_count=explicit_source_count,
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
        observed: Mapping[str, Sequence[str]],
        *,
        events: Iterable[Sequence[str]],
        arrows: Iterable[Sequence[str]] = (),
        sources: Mapping[str, Sequence[str]] | None = None,
        order: Sequence[str] | None = None,
    ) -> Case:
        """Construct a case from named alphabets, observed arrows and root incidences."""
        if not isinstance(observed, Mapping):
            raise ValueError("observed must map node IDs to their alphabets")
        if sources is None:
            sources = {}
        if not isinstance(sources, Mapping):
            raise ValueError("sources must map root IDs to their children")
        if not isinstance(events, Iterable) or isinstance(events, (str, bytes, bytearray, Mapping)):
            raise ValueError("events must be an iterable of outcome sequences")
        names = tuple(_name(name, "observed ID") for name in observed)
        parents = _named_parents(names, arrows)
        return cls.from_dict({
            "version": 1,
            "graph": {
                "observed": [
                    {
                        "id": name,
                        "outcomes": _sequence(observed[name], f"outcomes for {name!r}"),
                        "parents": [names[parent] for parent in group],
                    }
                    for name, group in zip(names, parents, strict=True)
                ],
                "sources": [
                    {"id": name, "children": _sequence(group, f"children for {name!r}")}
                    for name, group in sources.items()
                ],
            },
            "support": {
                "order": list(names) if order is None else _sequence(order, "order"),
                "events": [_sequence(row, f"events[{i}]") for i, row in enumerate(events)],
            },
        })

    def to_dict(self) -> dict[str, Any]:
        """Serialize version 1 using the internal observed order."""
        return {
            "version": 1,
            "graph": {
                "observed": [
                    {
                        "id": name,
                        "outcomes": list(alphabet),
                        "parents": [self.variables[parent] for parent in group],
                    }
                    for name, alphabet, group in zip(self.variables, self.alphabets, self.parents, strict=True)
                ],
                "sources": [
                    {"id": self.sources[i], "children": [self.variables[child] for child in self.source_children[i]]}
                    for i in range(self.explicit_source_count)
                ],
            },
            "support": {
                "order": list(self.variables),
                "events": [
                    [alphabet[outcome] for alphabet, outcome in zip(self.alphabets, event, strict=True)]
                    for event in self.events
                ],
            },
        }

    @property
    def fingerprint(self) -> str:
        """SHA-256 of the canonical JSON bytes."""
        payload = json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":")).encode("ascii")
        return sha256(payload).hexdigest()
