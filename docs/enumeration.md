# Enumerate finite supports

A catalogue holds the graph and its observed cardinalities fixed and varies the support over all sets of exactly `k` distinct events. Use a named case with the desired graph and cardinalities. Its supplied event rows only describe the input example. The catalogue generates the rows for each query.

With graph data already in Python, supply the ordered variable names, cardinalities, arrows and latent child sets directly. This query finds the two incompatible three-event representatives of a mixed-cardinality instrumental graph that survive e-separation.

```python
from classical_supports import classify_graph_supports

results = classify_graph_supports(
    ("X", "A", "B"), 3, cardinalities=(2, 3, 2),
    arrows=[("X", "A"), ("A", "B")], sources={"U": ("A", "B")},
    beyond="esep",
)
assert [code for code, status, _ in results if status == "incompatible"] == [31, 43]
```

## An instrumental graph

The example has arrows `X → A → B` and independent hidden roots, including one shared by `A` and `B`. Each variable has two outcomes. The following commands list incompatible three-event supports and distinguish those that survive the separation tests.

```sh
classical-supports catalogue examples/instrumental.json --events 3
classical-supports catalogue examples/instrumental.json --events 3 --beyond esep
classical-supports catalogue examples/instrumental.json --events 3 --symmetry none
```

The default produces seven representatives in the underlying catalogue. Three are incompatible. The CLI prints those three and any unresolved cases. The Python iterator also yields compatible supports.

| ID | Three events in X, A, B order | First exclusion |
|---:|---|---|
| 12 | 000, 001, 100 | e-separation after deleting A |
| 21 | 000, 010, 101 | support decision |
| 29 | 000, 011, 101 | support decision |

There are 56 labelled three-event candidates. Of the 24 incompatible labelled candidates, eight fail the separation test and 16 fail the support decision. With `--beyond dsep` all three incompatible representatives appear. With `--beyond esep` only IDs 21 and 29 appear.

```python
from pathlib import Path
from classical_supports import Case, SupportCatalogue, classify_supports, separation_relations

case = Case.from_json(Path("examples/instrumental.json").read_text())
codec = SupportCatalogue(case.cards, 3)
for number, status, reason in classify_supports(case, 3):
    rows = [codec.event(label) for label in codec.labels(number)]
    print(status, reason, number, rows)

assert separation_relations(case) == (((0, 2), (), (1,)),)
```

Query `symmetry="none"` for every labelled support. Use `"outcomes"` for a representative under independent permutations of each variable's alphabet. The default `"graph"` also identifies party permutations that preserve cardinalities, arrows, and the multiset of latent-source child sets. For example, the binary triangle has six such permutations and, across support sizes one through eight, 21 representatives. Seventeen are feasible. Four fail the support decision. The full support counts as one feasible class.

## Canonical IDs and filters

The last variable varies fastest in the mixed-radix event ID. Sort the event IDs and concatenate them as digits in base `prod(case.cards)` to obtain the support ID. Retain the support size when decoding leading zeros. The implementation uses arbitrary-precision Python integers. The representative has the smallest ID in its orbit.

Every outcome-canonical support contains the zero event and uses an initial segment of each alphabet of length at most `k`. The generator streams combinations satisfying these necessary bounds, checks canonicality and identifies graph-equivalent candidates. Binary canonicalization tries the independent bit flips mapping each support row to zero. For mixed alphabets it can use a compact table of outcome permutations. Larger alphabets use first-appearance labeling. For any row ordering the least column labeling numbers its symbols by order of appearance. Searching least next rows and branching over ties therefore includes a least lexicographic representative.

The graph computes all elementary relations `((a,b), C, D)` by deleting the observed nodes in `D`, moralizing the ancestors of the endpoints and conditioning set, and testing connectivity after removing `C`. Here `D=()` gives ordinary d-separation. The support violates such a relation if all deleted columns are constant across the support and, within some fiber of `C`, the projected `(a,b)` pairs omit a pair from the product of the two projections. This is the support criterion used in mDAG-analysis. A survivor still needs a support decision. Candidate-specific perfect-prediction restrictions can be supplied as `pp_relations=((output, (predictor, ...)), ...)` using party indices. Graph relabelings preserve these query restrictions.

`SupportCatalogue(cards,k).candidates()` enumerates outcome representatives without running the decision solver. If comparing whole support lists across party renamings, `codec.coherent(numbers)` applies the same party permutation to every member of the list and preserves multiplicities. `graph_automorphisms(case)` is available from `classical_supports.enumeration`.

## Search limits

`max_candidates` bounds labelled combinations for `"none"` or zero-anchored combinations over the used alphabets for the quotient modes. A separate `max_events_per_support` bound defaults to 10,000, including for a full support with only one candidate. Passing `None` explicitly removes this bound. The native iterator also takes `max_permutations` for cardinality-preserving party permutations tested and `max_separation_checks` for elementary graph queries. Their defaults are each one million. Exceeding a catalogue limit raises `EnumerationLimit`; the CLI reports `unknown`. Decision options such as `max_entries` and `timeout` apply per candidate. An inconclusive decision yields an `unknown` row and subsequent candidates can still be classified. The bounds count the stated search objects. Group actions, tests of row orderings for mixed alphabets, and decisions have separate costs.

## mDAG-analysis interface

`classical_supports.mdag_catalogue` provides NumPy-compatible `SupportTesting`, `SmartSupportTesting` and `CumulativeSupportTesting`. These retain the indexed parent lists, compressed and expanded arrays, coherent signatures, perfect-prediction restrictions and beyond-separation views. The legacy generator stops before the full support for sizes greater than one. Its historical signatures depend on this convention. The native API includes the full support.

The adapters implement the public behavior of mDAG-analysis at commit `361c9f900542a40f33d78ec4175ab203c6059b5b`. Candidate IDs and returned views were compared against that checkout on binary and mixed-cardinality graphs. A separate graph check compared 9,990 elementary queries against its semigraphoid implementation over 90 seeded random graphs with three to five observed nodes. [mDAG-analysis support enumeration](https://github.com/eliewolfe/mDAG-analysis/blob/361c9f900542a40f33d78ec4175ab203c6059b5b/supports.py) · [Separation filters](https://github.com/eliewolfe/mDAG-analysis/blob/361c9f900542a40f33d78ec4175ab203c6059b5b/supports_beyond_esep.py) · [Graph separation implementation](https://github.com/eliewolfe/mDAG-analysis/blob/361c9f900542a40f33d78ec4175ab203c6059b5b/semigraphoid.py)
