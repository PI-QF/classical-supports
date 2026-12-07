"""Observational reduction of a named latent DAG with unrestricted capacities."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence

from .model import Case, _children, _named_parents, _names, _observed_names, _sequence, _topological


def exogenize(
    observed: Sequence[str] | Mapping[str, Sequence[str]],
    hidden: Sequence[str],
    arrows: Iterable[Sequence[str]],
    *,
    events: Iterable[Sequence[int]] | Iterable[Sequence[str]],
    order: Sequence[str] | None = None,
    cardinalities: Sequence[int] | None = None,
) -> Case:
    """Reduce a latent DAG to observed arrows and independent roots.

    Each arrow is a (parent, child) pair. A directed path gives a projected
    observed arrow or hidden-root incidence when its interior is all hidden.
    The reduction concerns observed distributions with no fixed hidden state
    space sizes. Numeric events and optional cardinalities follow support order.
    A mapping from node IDs to string alphabets imports a legacy version 1 case.
    """
    observed_names = _observed_names(observed)
    hidden_names = _names(_sequence(hidden, "hidden"), "hidden")
    if set(observed_names).intersection(hidden_names):
        raise ValueError("observed and hidden node IDs must be distinct")
    names = (*observed_names, *hidden_names)
    observed_count = len(observed_names)
    parents = _named_parents(names, arrows)
    topological = _topological(parents)
    children = _children(parents)

    # An observed child is an endpoint, so its downstream paths do not
    # contribute to this node's projection.
    endpoints: list[set[int]] = [set() for _ in names]
    for node in reversed(topological):
        for child in children[node]:
            if child < observed_count:
                endpoints[node].add(child)
            else:
                endpoints[node].update(endpoints[child])

    projected_arrows = (
        (source, observed_names[child])
        for node, source in enumerate(observed_names)
        for child in sorted(endpoints[node])
    )
    sources = {
        name: [observed_names[child] for child in sorted(endpoints[node])]
        for node, name in enumerate(hidden_names, start=observed_count)
        if endpoints[node]
    }
    return Case.from_graph(
        observed, events=events, arrows=projected_arrows, sources=sources,
        order=order, cardinalities=cardinalities,
    )
