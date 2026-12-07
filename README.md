# classical-supports

Decide whether a classical causal graph with independent hidden sources can realize an exact observed support. From an incompatible support, search for probability inequalities that still detect an obstruction when the forbidden events acquire positive mass. Choose a fast Boolean verdict or retain independently replayable evidence.

The package accepts finite acyclic graphs, observed arrows, mixed finite outcome alphabets and independent sources of unrestricted cardinality. The graph names the variables, arrows and sources. Support rows contain nonnegative integers. Each column normally determines its own cardinality as one plus its largest observed value. For example, a column containing 0 and 2 implies cardinality 3. For exact support feasibility, adding unused local levels leaves the verdict unchanged. Padding matters for catalogues and for probabilities on noisy targets. Use `support.cardinalities` to declare those larger domains without changing the graph. The same witness search runs on each graph. A constructor also accepts DAGs with intermediate hidden variables.

## Try the W distribution

From a checkout, install the package. Python 3.11 or newer is required.

```sh
python -m pip install .
classical-supports decide examples/triangle-w.json --fast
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

## Choose a question

| Question | Command | Evidence |
| --- | --- | --- |
| Can this support occur? | `decide --fast` | A Boolean verdict. A resource limit gives an explicit inconclusive result. |
| Can these and only these complete events occur? | `decide` | A response table realizing the support or a propositional refutation with independently checked premises. |
| Which complete anchor events already force a forbidden occurrence? | `anchors` | A smaller full-event antecedent, when found, and a symmetrized union bound from the indexed cuts. |
| What can reweighting the forbidden full outcomes achieve with the anchors fixed? | `weighted` | A pointwise lower bound on the charged hit count and, when available, a matching exact upper bound. |
| Which literals can the antecedent drop, and which independent factors can a forbidden event gain? | `cover` | Named physical placements, an exhaustive case-split tree, an observable inequality and its exact target gap. |
| Which size-$k$ supports fail, up to outcome or graph symmetry, or beyond d/e-separation? | `catalogue` | Listings of excluded supports with the basis of each exclusion. |

The decision path, projected branch search and certificate replay use no LP. The optional full-anchor `weighted` path orchestrates SciPy’s `linprog(method="highs")` to select coefficient proposals. Exact counting or Boolean separation checks the claimed bounds. Install `.[witness]` to enable numerical optimization. A separate signed orbit LP for inflation experiments lives in the research repository.

For example, `classical-supports catalogue examples/triangle-w.json --events 3 --symmetry graph --beyond esep` lists the three-event exclusions that survive the e-separation filter. Choose `--symmetry none` for every labelled support, or `--symmetry outcomes` to identify only outcome relabelings. Use `--all-sizes` or `--up-to k` to include multiple support sizes. Library callers can stream candidate results with `classify_supports`. Install `.[mdag]` to use the NumPy-facing compatibility classes. [Enumeration API and symmetry conventions](docs/enumeration.md)

The compressed decision test is necessary and sufficient within the stated causal model. Finite resource caps can yield `unknown`. A witness from any branch applies to all classical distributions for the graph. The Hardy example gives an exact two-qubit test of this claim. [State, measurements and replay](docs/bell-hardy.md)

## Python API and integration

```python
from pathlib import Path
from classical_supports import Case, decide, discover_cover, is_compatible, noisy_support, verify

case = Case.from_json(Path("examples/triangle-w.json").read_bytes())
assert is_compatible(case) is False
decision = decide(case, mode="district", strategy="lazy")
assert verify(case, decision)
result = discover_cover(case, target=noisy_support(case, "1/10"), search="best")
assert verify(case, result) and result["gap"] == "33/8000"
```

Other projects can construct the same immutable case with `Case.from_graph` or `exogenize`, or exchange the versioned JSON through the CLI. No mDAG-analysis checkout is needed. Specify exact masses as integers or rational strings. Positive gaps mean violation. CLI exit codes are 0 for a completed result, 1 for a rejected certificate, 2 for input or I/O errors, and 3 for an inconclusive search. `-o FILE` writes JSON atomically. Use `--help` on each command for its resource limits. [Format, constructors and coordinate ordering](docs/format.md)

## Implementation and evidence

- [Decision algorithm and compression proof](docs/decision.md). Native Glucose through PySAT performs the Boolean search. The package builds the graph-specific encoding, generates cuts and checks the final proof. Compression preserves observed parent values, including paths that leave a district and re-enter it.
- [Witness tutorial](docs/witnesses.md). Work through independent bits, an instrumental graph and triangle W. Trace the physical backtracking proof separately from the SAT solver's learned clauses.
- [Projected branch search](docs/covers.md) and [fixed-anchor weighting](docs/weighted.md) describe their search spaces and what replay establishes.
- [Cross-implementation benchmarks](docs/benchmarks.md). The benchmark driver compares the same supports with Fraser's C generator, mDAG-analysis and QuantPossblCausInf, reporting verdicts, timings, memory and the limits of the comparison.

Install `.[test]` and run `python -m pytest -q` to reproduce the tests. Install `.[test,perf]` to exercise the optional Numba scanner. Coverage includes exhaustive small support spaces, planted classical models, observed-parent counterexamples, receipt tampering, and exact replay of the W noise thresholds. The benchmarks have separate optional dependencies.
