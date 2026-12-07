# Numeric graph and support format

A version 2 case describes observed variables, observed arrows, independent latent roots, and an exact support. Each listed outcome has strictly positive probability. Every unlisted outcome has probability zero.

~~~json
{
  "version": 2,
  "graph": {
    "observed": [
      {"id": "A", "parents": []},
      {"id": "B", "parents": ["A"]},
      {"id": "C", "parents": []}
    ],
    "sources": [
      {"id": "X", "children": ["B", "C"]}
    ]
  },
  "support": {
    "order": ["C", "A", "B"],
    "cardinalities": [2, 2, 4],
    "events": [
      [1, 1, 2],
      [0, 0, 0]
    ]
  }
}
~~~

This graph has the arrow $A\to B$. Hidden root $X$ supplies $B$ and $C$. The first event means $C=1$, $A=1$, and $B=2$.

## Graph fields

- `observed` lists at least one node. Each node has an `id` and a list of distinct observed `parents`. A parent can be declared before or after its child. The observed arrows must form a directed acyclic graph.
- `sources` lists the independent latent roots. Each has an `id` and a nonempty list of distinct observed `children`. Use an empty `sources` list when all roots are private. Every observed node without an incident source receives its own independent private root, including nodes with observed parents.
- Node and source IDs share one namespace. They are distinct, case-sensitive strings with at least one non-whitespace character.

An observed response can use its incident sources and its observed parents' outcomes. Independent private randomness at a node with an incident source can be included in that source and ignored by the source's other recipients. Version 2 takes direct incidences from latent roots to observed children. The Python reduction below handles interior latent nodes.

## Support fields

- `order` lists every observed ID exactly once. Each row of `events` has one outcome in that order. The list must be nonempty and its rows distinct.
- An outcome is a nonnegative integer. JSON strings, Booleans, and decimals such as `1.0` are invalid. Outcome indices are used as written.
- Optional `cardinalities` lists one positive integer per column of `support.order`. A column of cardinality $d$ allows indices $0$ through $d-1$. The declaration must include every observed index in that column. Omit `cardinalities` to infer each size as one plus that column's largest observed index.

In the example, $B$ uses indices 0 and 2. Index 1 is part of its alphabet and has no support event. Explicitly declaring cardinality 4 also keeps index 3 in the alphabet. Omitting the declaration would infer cardinality 3 for $B$. For a binary variable that only shows 0 on the support, explicitly declare 2 to include level 1 when evaluating probabilities off the support.

For dense probability data, supply one mass per complete outcome in Cartesian order across the graph's `observed` list, with its last variable changing fastest. Unused levels of a declared alphabet are still in this Cartesian order.

## Python representation

Use `Case.from_dict(decoded_json)` to validate decoded data or `Case.from_json(text)` to parse a string or bytes and check for duplicate object keys. Invalid input raises `ValueError`. `Case.to_dict()` always emits numeric version 2, with resolved `cardinalities`.

- `variables` lists observed IDs in graph declaration order. `cards` lists the corresponding cardinalities. `events` gives lexicographically sorted outcome tuples in this same observed order. The example produces `((0, 0, 0), (1, 2, 1))` with `cards == (2, 4, 2)`.
- `parents` gives the direct observed parent indices. `source_parents` and `source_children` give the direct incidence of independent roots and observed nodes. The first `explicit_source_count` entries of `sources` are the declared root IDs. Generated private IDs follow, prefixed by `@private:` with a numeric suffix if needed to avoid collisions. They are regenerated when a case is loaded.
- `topological` orders parents before children, preferring earlier graph declarations when there is a tie. `districts` lists components connected by sharing latent roots. Each component can include a chain of shared roots. Observed arrows do not join districts.
- `fingerprint` is the hexadecimal SHA-256 of `to_dict()` serialized as compact JSON with sorted object keys and ASCII string escapes. Reordering the support rows, permuting its columns with their order and cardinalities, or reordering parents or children within an edge list preserves it. The declarations of observed nodes and explicit sources set their numeric indices and enter the fingerprint.

~~~python
from classical_supports.model import Case

with open("case.json", "rb") as source:
    case = Case.from_json(source.read())

assert case.variables == ("A", "B", "C")
assert case.events == ((0, 0, 0), (1, 2, 1))
assert case.cards == (2, 4, 2)
assert case.districts == ((0,), (1, 2))
assert Case.from_dict(case.to_dict()).fingerprint == case.fingerprint
~~~

To construct the same case from Python graph components, pass ordered observed IDs, arrows, root incidences, and numeric events to `Case.from_graph`. The support `order` defaults to the observed declaration order. Explicit `cardinalities` follow the support `order`.

~~~python
case = Case.from_graph(
    ("A", "B", "C"),
    arrows=[("A", "B")],
    sources={"X": ("B", "C")},
    events=[(0, 0, 0), (1, 2, 1)],
    cardinalities=(2, 4, 2),
)
~~~

## Reduce a latent DAG

Use `exogenize` to construct a case from a DAG with explicitly declared observed nodes, hidden nodes, and directed arrows. This reduction preserves the possible observed distributions when local mechanisms are unrestricted and hidden state spaces have no prescribed size.

~~~python
from classical_supports.latent_dag import exogenize

case = exogenize(
    observed=("A", "B", "C", "D"),
    hidden=("U", "H", "K"),
    arrows=[("A", "H"), ("U", "H"), ("H", "B"), ("H", "C"),
            ("B", "K"), ("K", "D")],
    events=[(0, 0, 0, 0), (1, 1, 1, 1)],
)
assert case.parents == ((), (0,), (0,), (1,))
assert case.source_children == ((1, 2), (1, 2), (3,), (0,))
~~~

Draw a projected arrow for each directed path from one observed node to another with only hidden interior nodes. Each hidden node gives an independent root supplying all the observed endpoints it can reach through hidden interiors. Stop a path at its first observed endpoint. In the example, the roots for `U` and `H` both supply `B` and `C`, while the root for `K` supplies `D`. The projected arrow `B` to `D` carries the output of `B` across the hidden segment. Roots that reach no observed endpoint through hidden interiors are omitted.

For the forward reduction, express each node as a deterministic function of its parents and an independent random input. Substitute hidden responses recursively until each observed response depends only on observed parent values and the hidden random inputs that reach it before crossing another observed node. For the reverse construction, let each hidden node transmit a tuple carrying those observed values and hidden random inputs along the original hidden paths. This tuple can require a larger hidden state space. The guarantee is for unrestricted observational models. The returned case's `to_dict()` serializes the reduced graph.

## Import a version 1 case

Version 1 inputs declared each node's alphabet as named strings and wrote the support using those strings. The loader maps a version 1 outcome to its position in that alphabet and retains the alphabet's size. Legacy Python calls can still supply a mapping of observed names to string alphabets and pass string events. The resulting cases serialize as numeric version 2. New certificates bind to the numeric case fingerprint.

To replay an older certificate bound to custom outcome names, load its original version 1 case so the verifier can recover those names. Small numeric cases also recognize older fingerprints whose alphabet labels were the decimal strings of their indices. This lets the migrated examples replay their stored certificates.
