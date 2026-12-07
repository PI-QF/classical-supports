# Exact support decisions

The decision procedure tests a finite list of complete observed outcomes on an acyclic graph with independent classical sources of unrestricted cardinality. Directed observed edges, nonbinary alphabets and sources with any number of recipients are supported. The result concerns which outcomes have positive probability. Different positive weights on those outcomes define the same input.

```python
from pathlib import Path
from classical_supports.model import Case
from classical_supports.decision import decide, verify_decision

case = Case.from_json(Path("examples/triangle-w.json").read_text())
result = decide(case, mode="fraser", minimize_cuts=True)
assert result["status"] == "incompatible"
assert verify_decision(case, result)
```

## Boolean decisions

Use `is_compatible(case)` in loops that only consume a verdict. It returns an actual Boolean for a conclusive solve. When the supplied world, iteration, cut, entry or time budget runs out, it raises `DecisionInconclusive`; its `.reason` identifies the limit. Malformed inputs and native solver option errors retain their own exceptions.

```python
from classical_supports import DecisionInconclusive, is_compatible

try:
    compatible = is_compatible(case, strategy="lazy", timeout=5)
except DecisionInconclusive as err:
    print(err.reason)
```

The Boolean route shares all anchor constraints, source domains and forbidden clauses with the certified search. In lazy mode a candidate must pass the complete-world scan before the Boolean route accepts it. In eager and blocker mode the completed formula itself encodes every forbidden outcome, so SAT suffices. A native UNSAT verdict returns immediately, skipping the proof-producing second solve and its RUP replay. The Boolean route also skips certificate serialization and the list of indexed cuts retained for proof regeneration. Call `decide` to obtain reusable evidence. `solver_name` (default `"g4"`) and `solver_options` select a PySAT backend for Boolean queries. For a finite timeout, select a solver supporting limited solves and external interrupts. With an explicit `required` subset, both APIs ask about feasibility of that partial requirement.

On one warm run of the bundled triangle W example with the default district and lazy settings and the Python scanner, the median per-call time was 0.45 ms for `is_compatible` and 2.35 ms for `decide` (five batches of 17 calls per mode). The compatible W-plus-vacuum example took 0.16 ms and 0.23 ms respectively. These measurements include search and receipt construction where applicable and exclude imports.

## Which sources must be sampled?

Write $T$ for the required positive outcomes and $S$ for all allowed outcomes. By default $T=S$. Fraser's construction draws one independent complete source tuple for every element of $T$. Requiring the designated outcome on every corresponding draw has positive probability. Each fixed recombination of those draws has the original law, so it avoids the forbidden complement with probability one. Finitely many recombinations are involved. A draw exists on which every required outcome appears and no recombination produces a forbidden outcome. Keeping its labels gives finite tables, including when the original source spaces were continuous. Conversely, give every label in a satisfying finite table positive probability and sample the sources independently. This realizes all the designated anchors and stays inside $S$. [Fraser, §4.6](https://arxiv.org/pdf/1902.07091v2)

* `mode="fraser"` uses one label per required outcome at each source. Anchor number $i$ uses label $i$ everywhere. `"uncompressed"` is an alias.
* `mode="district"`, the default, connects observed nodes that share a hidden source and takes the connected components of these connections. For each component $D$, let $P_D$ contain the visible parents outside $D$ of its nodes. Assign a label to each distinct projection of $T$ onto $D\cup P_D$, in lexicographic order. Each shared source in $D$ uses this alphabet. In the anchor for outcome $e$, that source takes the label of the projection of $e$. At other worlds the sources vary independently.

To prove the second construction complete, begin with a satisfying Fraser table. For each district projection choose one designated run having that projection and retain its label at every source in that district. Every reduced combination occurs in the original grid. Evaluate a new anchor in the original graph's topological order. At each node the incident source labels match the retained representative, while all observed parents already have the representative's values. The output is consequently the required one. This argument also covers paths that leave a district and re-enter it.

A single-recipient source can use the distinct required outputs of its recipient as its labels. For fixed other inputs the label requests an output. The new mechanism returns it whenever attainable with the old private randomness and otherwise chooses an attainable default. At the anchor its requested output is attainable by the district construction. For any other run, old private values can reproduce each chosen output in topological order. If several sources serve only one node, one makes the request and the others may be constant.

In [the district re-entry example](../examples/district-reentry.json), there are seven outcomes and two latent sources. The ordinary product has 49 worlds. Projection onto district boundaries reduces this to 28; the private-source refinement reduces it to 14. Triangle W has a single district and no private source, so both modes use 27 worlds.

## Search and proof

A response entry is indexed by the values of its immediate source parents, followed by those of its immediate observed parents, each in the case's canonical order. Tables are flattened in row-major order. For an alphabet of size $c$, each slot uses `(c-1).bit_length()` Boolean variables, least significant bit first. Domain clauses eliminate codes above $c-1$. Singleton outcomes need no bits. For every required anchor, unit clauses fix the output bits at the prescribed parent values.

`strategy="lazy"` asks incremental Glucose4 for a candidate table. The scanner evaluates the original DAG in topological order, streaming product worlds until it finds a batch of forbidden occurrences or exhausts the grid. Given world $w$ and forbidden complete outcome $f$, one clause forbids the conjunction of all response bits that would produce $f$ in $w$. This excludes the current candidate and is valid for every compatible table. Repeated separation terminates on the finite grid when resources suffice. A compatible result includes the complete table. An incompatible result includes the indexed cuts and a checked propositional refutation. `strategy="eager"` generates all these cuts before its first search. Optional `minimize_cuts=True` deletion-minimizes the final indexed cuts under the full anchor assumptions. Several inclusion-minimal cores can exist.

`strategy="blockers"` uses a different encoding for graphs with several districts. Fix a complete forbidden outcome $f$, including all its observed parent values. Within a district find all local source tuples whose responses reproduce its part of $f$. The full set of source tuples producing $f$ is the Cartesian product of these district sets, since independently chosen local tuples combine and topological evaluation preserves the pinned parent values. At least one district set must therefore be empty. The formula allocates a selector for each district and projected forbidden pattern, shares it across full outcomes, and requires some blocking selector for each forbidden outcome. A selected row must fail on every local source tuple. Rows seen at a required anchor cannot block and have no selector. This path enumerates the forbidden complement and local tuples and can avoid a much larger global product. Its certificate has `basis="district-fibers"`. A compatible table can be verified by the same empty-fiber checks. A blocker refutation contains no indexed global cuts for probability extraction.

For exclusion, the engine regenerates the selected formula and obtains a Glucose proof. It retains the clause additions and checks reverse unit propagation (RUP) for each addition through the final empty clause. If a native trace has a step that fails RUP, exhaustive binary splitting can rebuild a RUP proof within the configured limits. Ignoring deletion steps is sound because retaining more valid clauses preserves a unit contradiction. The Python verifier regenerates every premise from the case and independently checks the integer clauses with watched-literal unit propagation. Compatible receipts are checked against the original graph, source domains, ordered anchors and all relevant source tuples. Verification requires only the Python standard library. Timings and search counters are informational.

## Sparse contexts and legacy replay

The default `storage="auto"` uses sparse local slots when the dense allocation would exceed the entry budget, or the theoretical table is large compared with the number of visited worlds. For instance, 65 binary nodes can share one source while the last node receives the other 64 observed outputs. The all-zero/all-one support needs only two worlds, yet its last response table has $2^{65}$ theoretical entries. Sparse search allocates the 130 anchor contexts and represents every unmentioned response by zero.

Choose `storage="sparse"` to force this form for a lazy or eager indexed-world search; `storage="dense"` fixes the consecutive slot numbering. District blockers currently use dense indexing. Sparse models store nonzero triples `[node, local_context, outcome]` ordered by node and context. The context encodes immediate observed-parent values first, then source labels. Sparse exclusions allocate CNF variables in first-encounter order along the ordered anchors and retained cuts. Binary outputs use one signed bit; larger alphabets use exactly-one constraints. Sparse receipts carry `storage="sparse-qpc-v1"`. This layout in Fraser mode can replay historical QPC indexed-world proofs as well as its sparse models. Python integers support context IDs beyond 64 bits. The entry budget applies to allocated contexts in sparse mode, with a separate safety ceiling of four times that budget (at least 1,024) on allocated SAT variables. Sparse world searches use a Python dictionary lookup.

## Partial anchor queries and budgets

Supply a `required` subset of the encoded integer tuples in `case.events` to ask whether a law can realize those positives while avoiding everything outside the full support. An empty subset is realized by a constant table producing any allowed event. A satisfiable strict subset returns `requirements-satisfied`. Its table establishes that partial statement. An empty required subset has a constant witness at any one allowed event. An `incompatible` result for a strict subset also excludes the requested full support, and its proof retains precisely which positives were assumed.

The default global grid cap is one million worlds for the lazy and eager strategies. When every joint outcome is allowed, search and replay skip the global scan and its cap. Replay still checks the table domains and every required anchor. The default response-table cap is one million slots. Blockers enumerate local tuples and use the clause cap in place of the global world cap. The default search budgets allow 10,000 iterations and 100,000 indexed cuts or district clauses. The proof budget defaults to 20 million literal slots, counting one additional slot per clause. Set `max_proof_literals`, `max_worlds`, `max_entries`, `max_iterations`, `max_cuts`, `batch_size` and a wall-clock `timeout` in seconds as appropriate. `scan_backend="python"` selects the reference loop. The optional `"numba"` and default `"auto"` scanner can use compiled batches on eligible grids. A resource stop returns `unknown`, which the verifier rejects as a decision certificate.

Replay accepts optional `max_worlds`, `max_entries`, `max_fiber_clauses` and `max_proof_literals` limits. Increase them to replay larger trusted jobs. The certificate is bound to the canonical case fingerprint and the query's anchor schedule. To extract a probability witness using independent full-event anchors, choose `mode="fraser"` and an indexed-cut strategy. Shared district anchors have a different joint law.

### Compiled world scans

Install the optional accelerator with `python -m pip install '.[perf]'`. The compiled loop evaluates the original graph in topological order and returns indexed forbidden outcomes in the same order as the Python evaluator. Python handles indices outside the signed 64-bit range. A finite deadline uses Python until the compiled kernel has completed its first call in the process, because compilation itself cannot be interrupted by the scan deadline.

On Linux x86-64 with Python 3.12 and Numba 0.65.1 we timed a complete scan of three independent outputs with 8, 7 and 3 outcomes, at Fraser order 56. The allowed outcomes were all 56 triples `(a,b,0)` and the response table returned zero at every entry. All 175,616 worlds therefore had to be visited. These are scanner timings, with graph construction and SAT solving outside the measured interval. Peak RSS is for the whole process.

| Evaluator | First scan | Subsequent scans | Peak RSS |
| --- | ---: | ---: | ---: |
| Python | 0.187 s | 0.164–0.193 s | 11.6 MiB |
| Numba, fresh process and empty compilation cache | 4.938 s | 0.0055–0.0070 s | 208.8 MiB |
| Numba, fresh process and populated compilation cache | 1.024 s | 0.0042–0.0099 s | 172.4 MiB |

The first Numba interval includes its imports and kernel setup. Automatic selection keeps small scans in Python. For larger scans it uses the compiled loop once warm, or when the nominal grid size or prior work in Python reaches the cold-start threshold. Selecting `scan_backend="numba"` explicitly is useful for repeated scans in one long-lived process. Increasing the size of a grid can still leave an individual scan short when it finds enough forbidden occurrences early.
