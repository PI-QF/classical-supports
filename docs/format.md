# Named graph and support format

A version 1 case describes a finite observed alphabet at each device, observed arrows, independent latent roots, and an exact support. A support lists the outcomes that must each have strictly positive probability. Every unlisted outcome must have probability zero.

~~~json
{
  "version": 1,
  "graph": {
    "observed": [
      {"id": "A", "outcomes": ["off", "on"], "parents": []},
      {"id": "B", "outcomes": ["low", "middle", "high"], "parents": ["A"]},
      {"id": "C", "outcomes": ["0", "1"], "parents": []}
    ],
    "sources": [
      {"id": "X", "children": ["B", "C"]}
    ]
  },
  "support": {
    "order": ["C", "A", "B"],
    "events": [
      ["1", "on", "high"],
      ["0", "off", "low"]
    ]
  }
}
~~~

In this graph the observed arrow is $A\to B$. Hidden root $X$ supplies both $B$ and $C$. The support event `["1", "on", "high"]` means $C=1$, $A=\text{on}$ and $B=\text{high}$. Use strings even for outcomes named `"0"` or `"1"`.

## Graph fields

- `observed` contains at least one node. Each node has an `id`, a nonempty list of distinct `outcomes`, and a list of distinct observed `parents`. A parent can be declared before or after its child. The observed arrows must form a directed acyclic graph.
- `sources` lists the independent latent roots. Each source has an `id` and a nonempty list of distinct observed `children`. Use an empty `sources` list for a graph with no explicit latent roots. Every observed node without an incident source receives its own independent private root, including nodes with observed parents.
- Node IDs and source IDs share one namespace and must be unique. IDs and outcome names are case-sensitive strings with at least one non-whitespace character. Outcome names may repeat across different nodes.

A source is independent of every other source. It can influence several observed children. An observed arrow supplies the parent outcome to the child. At each node the local response can use its incident sources and the values of its observed parents. An observed node with a latent parent can use independent private randomness by including that random seed in one incoming source and having the other recipients ignore it. Version 1 accepts latent roots whose children are observed. See the Python reduction below for graphs with interior latent nodes.

## Support fields

`order` is a permutation of all the observed IDs. Each row of `events` specifies one outcome for each ID in that order. The list must be nonempty and its rows distinct. A row with an omitted value, an outcome outside that node's alphabet, or the wrong number of entries is invalid. Every listed field is required. The parser rejects extra fields and versions other than the integer `1`.

## Python representation

Use `Case.from_dict(decoded_json)` to validate decoded data or `Case.from_json(text)` to parse a JSON string or bytes and also check for duplicate object keys. Invalid data raises `ValueError`. `Case.to_dict()` returns version 1 data with canonical support ordering.

- `variables` and each entry of `alphabets` retain the graph declaration order. `cards` gives the corresponding alphabet sizes.
- `parents` gives the direct observed parent indices. `source_parents` and `source_children` give the direct incidence of independent roots and observed nodes. The first `explicit_source_count` entries of `sources` are the declared root IDs in order, followed by generated private IDs. The generated IDs start with `@private:` and have a numeric suffix if needed to avoid collisions. They are regenerated on load from the explicit graph.
- `topological` lists the observed indices in an order where every parent precedes its children. Ties prefer earlier declarations. `districts` lists the components connected by shared latent roots, allowing chains of shared roots. Observed arrows do not join districts.
- `events` consists of tuples of outcome indices in the graph's observed order. Rows are sorted lexicographically. In the example above the encoded events are `((0, 0, 0), (1, 2, 1))`.
- `fingerprint` is the hexadecimal SHA-256 of `to_dict()` serialized as compact JSON with sorted object keys and ASCII string escapes. It is unchanged by reordering support rows, permuting support columns along with their `order`, or reordering the parents or children within an edge list. Observed, source and alphabet declaration orders define the internal indices and enter the fingerprint.

~~~
from classical_supports.model import Case

with open("case.json", "rb") as source:
    case = Case.from_json(source.read())

assert case.variables == ("A", "B", "C")
assert case.events == ((0, 0, 0), (1, 2, 1))
assert case.districts == ((0,), (1, 2))
assert Case.from_dict(case.to_dict()).fingerprint == case.fingerprint
~~~

To construct a case from graph components in Python, pass named alphabets, arrows, and roots to `Case.from_graph`. Its `order` argument defaults to the observed mapping order.

~~~python
case = Case.from_graph(
    {"A": ("off", "on"), "B": ("low", "middle", "high"), "C": ("0", "1")},
    arrows=[("A", "B")],
    sources={"X": ("B", "C")},
    events=[("off", "low", "0"), ("on", "high", "1")],
)
~~~

## Reduce a latent DAG

Use `exogenize` to construct a case from a DAG with explicitly declared observed nodes, hidden nodes, and directed arrows. This reduction preserves the possible observed distributions when local mechanisms are unrestricted and hidden state spaces have no prescribed size.

~~~python
from classical_supports.latent_dag import exogenize

case = exogenize(
    observed={"A": ("0", "1"), "B": ("0", "1"), "C": ("0", "1"), "D": ("0", "1")},
    hidden=("U", "H", "K"),
    arrows=[("A", "H"), ("U", "H"), ("H", "B"), ("H", "C"),
            ("B", "K"), ("K", "D")],
    events=[("0", "0", "0", "0"), ("1", "1", "1", "1")],
)
assert case.parents == ((), (0,), (0,), (1,))
assert case.source_children == ((1, 2), (1, 2), (3,), (0,))
~~~

Draw a projected arrow for each directed path from one observed node to another with only hidden interior nodes. Each hidden node gives an independent root supplying all the observed endpoints it can reach through hidden interiors. Stop a path at its first observed endpoint. In the example, the roots for `U` and `H` both supply `B` and `C`, while the root for `K` supplies `D`. The observed arrow `B` to `D` carries the output of `B` across the hidden segment. Roots that reach no observed endpoint through hidden interiors are omitted.

For the forward reduction, express each node as a deterministic function of its parents and an independent random input. Substitute the hidden responses recursively until each observed response depends only on observed parent values and the hidden random inputs that can reach it without crossing another observed node. For the reverse construction, let each hidden node transmit a tuple carrying those observed values and hidden random inputs along the original hidden paths. This tuple may require a larger hidden state space than the original model used. The guarantee is for unrestricted observational models.

The returned `Case` uses the same format and solver interface as a graph originally supplied with independent roots. Its `to_dict()` serializes the reduced graph.
