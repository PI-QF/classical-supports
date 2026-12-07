# classical-supports

Decide whether a classical causal graph with independent hidden sources can realize an exact observed support. From an incompatible support, search for probability inequalities that still detect an obstruction when the forbidden events acquire positive mass. Every reported model, exclusion and inequality has a replayable certificate.

The package accepts finite acyclic graphs, observed arrows, mixed finite outcome alphabets and independent sources of unrestricted cardinality. The input names every variable, source, outcome and support coordinate. The same witness search runs on each graph. A constructor also accepts DAGs with intermediate hidden variables.

## Try the W distribution

From a checkout, install the package and its numerical optimizer. Python 3.11 or newer is required.

```sh
python -m pip install '.[witness]'
classical-supports decide examples/triangle-w.json -o decision.json
classical-supports verify examples/triangle-w.json decision.json
classical-supports cover examples/triangle-w.json --noise 1/10 -o spiral.json
classical-supports explain examples/triangle-w.json spiral.json
classical-supports evaluate examples/triangle-w.json spiral.json --noise 1/10
```

The decision is `incompatible`. The cover discovers three independent singletons on the left and four branch conclusions on the right. In the notation of Example 6 of the inflation paper it gives

$$
p_A(1)p_B(1)p_C(1) \leq p_{ABC}(000)
 + p_{AB}(11)p_C(1)+p_{AC}(11)p_B(1)+p_{BC}(11)p_A(1).
$$

At 10% uniform white noise the left side is $343/8000$, the right side is $31/800$, and the gap is $33/8000$. The basis for multiplying a forbidden pair by the allowed singleton is visible in the certificate: the named source draws are disjoint, and the branch already implies all three outcomes. [Original inflation paper, Eqs. (42)–(43)](https://arxiv.org/abs/1609.00672) · [How the search constructs the cover](docs/covers.md)

A larger search simultaneously prices positive and forbidden cylinders at order two. For this W family its six active rows give a witness with a white-noise threshold of **19.9554%**. At the target below its exact primal and dual agree. The threshold is the first zero of this witness along the specified noise line.

```sh
classical-supports orbit examples/triangle-w.json --noise 199/1000 -o web.json
classical-supports verify examples/triangle-w.json web.json
classical-supports evaluate examples/triangle-w.json web.json --noise 199/1000
```

## Choose a question

| Question | Command | Evidence |
| --- | --- | --- |
| Can these and only these complete events occur? | `decide` | A response table realizing the support or a propositional refutation with independently checked premises. |
| Which complete anchor events already force a forbidden occurrence? | `anchors` | A smaller full-event antecedent, when found, and a symmetrized union bound from the indexed cuts. |
| What can reweighting the forbidden full outcomes achieve with the anchors fixed? | `weighted` | A pointwise lower bound on the charged hit count and, when available, a matching exact upper bound. |
| Which literals can the antecedent drop, and which independent factors can a forbidden event gain? | `cover` | Named physical placements, an exhaustive case-split tree, an observable inequality and its exact target gap. |
| What gap is attainable by signed, averaged placements in a specified finite family? | `orbit` | A nonnegative slack on every deterministic table orbit, and an exact optimality certificate when recovered. |

The same machinery finds a quantum violation in the Bell graph with independent settings. An exact two-qubit Hardy distribution with $1/32$ depolarizing noise has all 16 outcomes present and violates the discovered orbit witness by $5/12288$. Run `python -S -m examples.bell_hardy` from the checkout to replay the stored proof and recompute the Born probabilities. [State, measurements and full probability table](docs/bell-hardy.md)

The compressed decision test is necessary and sufficient if it finishes. Each inequality is valid for all classical laws of the supplied graph. Discovery is bounded. An `unknown` result records a resource stop or a search without a certified witness. A verified `no_violation` result from `orbit` is specific to its target, candidate family, order, symmetry and normalization. Optimizing a gap at one target and maximizing a noise threshold along a line are different objectives.

## Python API and integration

```python
from pathlib import Path
from classical_supports import Case, decide, discover_cover, noisy_support, verify

case = Case.from_json(Path("examples/triangle-w.json").read_bytes())
decision = decide(case, mode="district", strategy="lazy")
assert verify(case, decision)
result = discover_cover(case, target=noisy_support(case, "1/10"), search="best")
assert verify(case, result) and result["gap"] == "33/8000"
```

Other projects can construct the same immutable case with `Case.from_graph` or `exogenize`, or exchange the versioned JSON through the CLI. No mDAG-analysis checkout is needed. Specify exact masses as integers or rational strings. Positive gaps mean violation. CLI exit codes are 0 for a completed result, 1 for a rejected certificate, 2 for input or I/O errors, and 3 for an inconclusive search. `-o FILE` writes JSON atomically. Use `--help` on each command for its resource limits. [Format, constructors and coordinate ordering](docs/format.md)

## Implementation and evidence

- [Decision algorithm and compression proof](docs/decision.md). Native Glucose through PySAT performs the Boolean search. The package builds the graph-specific encoding, generates cuts and checks the final proof. Compression preserves observed parent values, including paths that leave a district and re-enter it.
- [Witness tutorial](docs/witnesses.md). Work through independent bits, an instrumental graph and triangle W. Trace the physical backtracking proof separately from the SAT solver's learned clauses.
- [Projected branch search](docs/covers.md), [fixed-anchor weighting](docs/weighted.md) and [signed orbit optimization](docs/orbits.md). Each describes its search space and what replay establishes.
- [Cross-implementation benchmarks](docs/benchmarks.md). The benchmark driver compares the same supports with Fraser's C generator, mDAG-analysis and QuantPossblCausInf, reporting verdicts, timings, memory and the limits of the comparison.

Install `.[test]` and run `python -m pytest -q` to reproduce the tests. Install `.[test,perf]` to exercise the optional Numba scanner. Coverage includes exhaustive small support spaces, planted classical models, observed-parent counterexamples, receipt tampering, and exact replay of the W noise thresholds. The benchmarks have separate optional dependencies.
