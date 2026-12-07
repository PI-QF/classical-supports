# classical-supports

Decide whether a classical causal graph with independent hidden sources can realize an exact observed support. From an incompatible support, search for probability inequalities that still detect an obstruction when the forbidden events acquire positive mass. Choose a fast Boolean verdict or retain independently replayable evidence.

The package accepts finite acyclic graphs, observed arrows, finite integer outcomes of varying cardinalities and independent sources of unrestricted cardinality. The graph names the variables, arrows and sources. Support rows contain nonnegative integers. Each column normally determines its own cardinality as one plus its largest observed value. For example, a column containing 0 and 2 implies cardinality 3. For exact support feasibility, adding unused local levels leaves the verdict unchanged. Padding matters for catalogues and for probabilities on noisy targets. Use `support.cardinalities` to declare those larger domains without changing the graph. The same witness search runs on each graph. A constructor also accepts DAGs with intermediate hidden variables.

## Try the W distribution

From a checkout, install the package. Python 3.11 or newer is required.

```sh
python -m pip install .
classical-supports decide examples/triangle-w.json --fast
classical-supports decide examples/triangle-w.json -o decision.json
classical-supports verify examples/triangle-w.json decision.json
classical-supports witness examples/triangle-w.json --noise 1/10 -o spiral.json
classical-supports explain examples/triangle-w.json spiral.json
classical-supports evaluate examples/triangle-w.json spiral.json --noise 1/10
```

The decision is `incompatible`. The cover discovers three independent singletons on the left and four branch conclusions on the right. In the notation of Example 6 of the inflation paper it gives

$$
p_A(1)p_B(1)p_C(1) \leq p_{ABC}(000)
 + p_{AB}(11)p_C(1)+p_{AC}(11)p_B(1)+p_{BC}(11)p_A(1).
$$

At 10% uniform white noise the left side is $343/8000$, the right side is $31/800$, and the gap is $33/8000$. Each nonzero branch already fixes an allowed singleton on draws independent of the forbidden pair. Charging their product makes that branch cheaper. [Original inflation paper, Eqs. (42)–(43)](https://arxiv.org/abs/1609.00672) · [How the search constructs the cover](docs/covers.md)

## Choose the question

| Question | Command | What the checker establishes |
| --- | --- | --- |
| Can the support occur? | `decide --fast` or `decide` | A Boolean verdict, optionally backed by response tables or a propositional refutation. |
| Which size-$k$ supports fail, up to symmetry or beyond d/e-separation? | `catalogue` | Excluded supports and the basis of each exclusion. |
| Which marginals suffice for a short proof? | `witness` | An exhaustive tree whose leaves name a charged event or a conflicting response. |
| What follows directly from the indexed SAT cuts? | `witness --from-refutation` | A full-anchor inequality obtained by counting the forbidden occurrences in a Fraser refutation. |
| What is the strongest normalized guarantee for fixed full-event anchors? | `witness --goal anchor_guarantee` | A lower bound on the charged hit count, with an exact optimality certificate when found. |
| Which inequality has the largest gap at a specified law? | `witness --goal target_gap --target law.json` | Pointwise coverage by nonnegative rational charges, plus a matching bound for the fixed root and pool when available. |
| Which discovered inequality tolerates the most uniform noise? | `witness --goal white_noise` | An exact polynomial and an isolating interval for its first loss of strict violation. |

Antecedent relaxation chooses which anchor literals to keep. The resulting search can use unit charges and an explicit tree, or fit fractional charges to the physically measurable conclusions. A single placement tests every consistent completion of the named antecedent. Pooled placements count its occurrences over source-copy relabellings and test how many charged conclusions occur in that same completion.

For triangle W, the fixed full-anchor guarantee tolerates **5.6050%** uniform noise. The readable Spiral proof tolerates **11.2135%**. Fitting fractional charges on a two-copy layout raises this to **11.4538%** for one antecedent placement and **19.9554%** for pooled placements. These are first-loss thresholds for the returned inequalities. The defaults use a bounded search over roots, layouts and candidate products. [Reproduce the four receipts](docs/witnesses.md)

```sh
python -m pip install '.[witness]'
classical-supports witness examples/triangle-w.json --goal white_noise --max-roots 1 --max-layouts 1 -o pooled.json
classical-supports verify examples/triangle-w.json pooled.json
classical-supports explain examples/triangle-w.json pooled.json
```

Support decisions use PySAT. Tree discovery and proof replay use the Python standard library. Fractional fitting uses SciPy’s HiGHS interface to propose weights on a finite Boolean cover problem. Enumeration checks every relevant completion, or a PySAT counterexample query supplies a refutation checked by unit propagation. The same checks apply to rational coefficients proposed by other means. [Cover construction and verification](docs/covers.md)

For example, `classical-supports catalogue examples/triangle-w.json --events 3 --symmetry graph --beyond esep` lists the three-event exclusions that survive the e-separation filter. Choose `--symmetry none` for every labelled support, or `--symmetry outcomes` to identify only outcome relabelings. Use `--all-sizes` or `--up-to k` to include multiple support sizes. Library callers can stream candidate results with `classify_supports`. Install `.[mdag]` to use the NumPy-facing compatibility classes. [Enumeration API and symmetry conventions](docs/enumeration.md)

The compressed decision test is necessary and sufficient within the stated causal model. Finite resource caps can yield `unknown`. A witness from any branch applies to all classical distributions for the graph. The Hardy example gives an exact two-qubit test of this claim. [State, measurements and replay](docs/bell-hardy.md)

## Python API and integration

```python
from pathlib import Path
from classical_supports import Case, decide, discover_witness, is_compatible, noisy_support, verify

case = Case.from_json(Path("examples/triangle-w.json").read_bytes())
assert is_compatible(case) is False
decision = decide(case, mode="district", strategy="lazy")
assert verify(case, decision)
result = discover_witness(case, target=noisy_support(case, "1/10"), search="best")
assert verify(case, result) and result["gap"] == "33/8000"
```

Other projects can construct the same immutable case with `Case.from_graph` or `exogenize`, or exchange the versioned JSON through the CLI. No mDAG-analysis checkout is needed. Specify exact masses as integers or rational strings. Positive gaps mean violation. CLI exit codes are 0 for a completed result, 1 for a rejected certificate, 2 for input or I/O errors, and 3 for an inconclusive search. `-o FILE` writes JSON atomically. Use `--help` on each command for its resource limits. [Format, constructors and coordinate ordering](docs/format.md)

## Implementation and evidence

- [Decision algorithm and compression proof](docs/decision.md). Native Glucose through PySAT performs the Boolean search. The package builds the graph-specific encoding, generates cuts and checks the final proof. Compression preserves observed parent values, including paths that leave a district and re-enter it.
- [Witness tutorial](docs/witnesses.md). Work through independent bits, an instrumental graph and triangle W. Trace the physical backtracking proof separately from the SAT solver's learned clauses.
- [Antecedent relaxation and fractional fitting](docs/covers.md) and [fixed-anchor weighting](docs/weighted.md) describe their search spaces and what replay establishes.
- [Cross-implementation benchmarks](docs/benchmarks.md). The benchmark driver compares the same supports with Fraser's C generator, mDAG-analysis and QuantPossblCausInf, reporting verdicts, timings, memory and the limits of the comparison.

Install `.[test]` and run `python -m pytest -q` to reproduce the tests. Install `.[test,perf]` to exercise the optional Numba scanner. Coverage includes exhaustive small support spaces, planted classical models, observed-parent counterexamples, receipt tampering, and exact replay of the W noise thresholds. The benchmarks have separate optional dependencies.
