# Matched support-decision benchmarks

The benchmark compares complete observational support decisions on the same typed graphs and supports. It runs both package modes with eager and lazy cuts, the public QuantPossblCausInf implementation, the eager mDAG-analysis encoding, and the original Fraser C DIMACS generator on its audited fragment. An optional run compares district blockers with lazy and eager cuts on the same district grid. Each conclusive row includes a checked model or refutation.

## Reproduce

Run from the repository root on Linux with Python 3.12, Git and GCC. The extra packages below are for the reference measurements and do not change the install requirements of `classical-supports`.

```sh
python3.12 -m venv /tmp/classical-supports-bench-env
/tmp/classical-supports-bench-env/bin/python -m pip install -r benchmarks/requirements-reference.txt

git clone https://github.com/tcfraser/possibilistic_causality.git /tmp/cs-fraser-c
git -C /tmp/cs-fraser-c checkout --detach ae1fb0300d7ecd8c8f47f6295cbe00e136bb653a
git clone https://github.com/eliewolfe/mDAG-analysis.git /tmp/cs-mdag
git -C /tmp/cs-mdag checkout --detach 361c9f900542a40f33d78ec4175ab203c6059b5b
git clone https://github.com/eliewolfe/QuantPossblCausInf.git /tmp/cs-qpc
git -C /tmp/cs-qpc checkout --detach f5c0103aaa1abe99e190d2518c0b5ad1f810535b

NUMBA_CACHE_DIR=/tmp/cs-bench-numba /tmp/classical-supports-bench-env/bin/python benchmarks/bench.py \
  --backend c --c-source /tmp/cs-fraser-c \
  --backend mdag --mdag-source /tmp/cs-mdag \
  --backend qpc --qpc-source /tmp/cs-qpc \
  --backend fraser-lazy --backend fraser-eager \
  --backend district-lazy --backend district-eager \
  --warmups 1 --repeats 5 --timeout 10 --worker-timeout 120 \
  > /tmp/classical-supports-benchmarks.json
```

The runner checks the reference revisions and tracked source contents. It compiles the unmodified Fraser library units with [a small benchmark adapter](../benchmarks/fraser_driver.c) using `gcc -O2 -std=gnu17 -include sys/types.h`. It uses PySAT's Glucose4 for every SAT path. The original MiniSat and Lingeling submodules are unnecessary for this comparison. To run the local modes alone, omit all backend and reference options. To run a subset, use repeated `--case` and `--backend` flags. The [smoke test](../tests/test_benchmarks.py) exercises one SAT case and one UNSAT case without fetching external code.

## Cases and verification

| Case | Support and graph | Expected decision |
| --- | --- | --- |
| `w` | Binary triangle with exactly one excited output | Incompatible |
| `w-vacuum` | Binary triangle with exactly one excited output or `000` | Compatible |
| `square-parity` | Four independent edge sources and binary outputs on the square. Outputs satisfy $a\mathbin{\mathrm{xor}}b=1\mathbin{\mathrm{xor}}(cd)$. | Incompatible |
| `three-pairs` | Three disjoint bipartite sources. Each pair outputs its shared bit independently of the other pairs. | Compatible |
| `uc-trits` | Unrelated Confounders with alphabets $(3,2,3)$, arrows from $B$ to both wings and support `000,101,202` | Incompatible |
| `mixed-arrow` | Alphabets $(6,2,1)$, arrow $B\to A$, and support `000,500,310` | Compatible |

- **Fraser C.** Uses exactly $k=|S|$ latent labels per source. The unmodified writer uses a Boolean helper for each world and supported event and leaves the witness worlds free. Conclusive runs compare every emitted clause against an independently generated formula for the audited binary graph with no observed arrows. They check SAT models both in CNF and by evaluating the decoded deterministic responses. They check UNSAT by reverse unit propagation (RUP) on the generated CNF. The two mixed-alphabet/arrow cases are out of scope for this adapter. The pinned C writer combines observed- and latent-parent digits in the same index range and increments an uninitialized parent count. The test therefore checks the actual emitted formula rather than assuming the writer's general correctness. [Pinned writer](https://github.com/tcfraser/possibilistic_causality/blob/ae1fb0300d7ecd8c8f47f6295cbe00e136bb653a/sat_builder/cnf_file_io.c#L25-L213) · [Parent allocation](https://github.com/tcfraser/possibilistic_causality/blob/ae1fb0300d7ecd8c8f47f6295cbe00e136bb653a/sat_builder/graph.c#L191-L250)
- **mDAG-analysis.** Calls upstream `SupportTester` methods to compile the eager forbidden-event clauses, standing outcome clauses, and diagonal requirements. It adds the diagonal requirements as units rather than solver assumptions so that the replay formula is explicit. It uses a fresh tester on each trial, without cross-case clause caching or optional core shrinking. The benchmark checks CNF models and RUP traces and evaluates the decoded deterministic SAT model over all source combinations. For a nonbinary response with several true outcomes, it chooses the first. The upstream compiler supplies the meaning of the UNSAT clauses. [Pinned encoding](https://github.com/eliewolfe/mDAG-analysis/blob/361c9f900542a40f33d78ec4175ab203c6059b5b/supports.py#L249-L335)
- **QuantPossblCausInf.** Calls public `compile_classical`, `solve_classical` and `verify_classical` on the fixed revision. The lazy solver checks its exact result before returning, including an exhaustive model scan or RUP replay. The replay column times a separate invocation with the saved in-memory evidence. [Pinned implementation](https://github.com/eliewolfe/QuantPossblCausInf/blob/f5c0103aaa1abe99e190d2518c0b5ad1f810535b/src/quantpossbl/classical.py#L429-L501)
- **Local package.** Calls `decide` and `verify_decision`. The standard Fraser mode uses the same complete support bound as the reference encodings. District mode uses checked projections to reduce source cardinalities. Both lazy and eager strategies solve the same decision problem within their respective complete grids. The local public call includes compilation, search, and certificate production. Its replay time is the separate verifier call. [Decision API](../classical_supports/decision.py)

## Measurement protocol

Each backend–case pair runs in its own Python worker. The worker performs one warm-up and five measured trials, recreating the compiler and solver state in each trial. The harness sets one thread for OpenMP, BLAS and Numba and uses a single Glucose4 instance at a time. Report the median of each timing column and the Linux process high-water RSS in MiB. Python imports are outside the stage timings and their memory still appears in RSS. QuantPossblCausInf can pay Numba initialization during the warm-up. The report includes the first run separately. Use a fresh cache directory to include compilation in that first run and a prewarmed cache for routine comparisons.

Reference compilation means C input preparation, generator process and DIMACS parsing, the mDAG eager formula assembly, or QuantPossblCausInf's topology and support compilation. The solve column also includes solver loading, evidence capture, and any checks included in the public solver call. The replay column includes the C encoding audit and projected model or proof check. The local API reports compilation and solve together. Each total is a median of complete trials and may differ from the sum of independent stage medians.

The C child reports its Linux memory-map peak RSS (`VmHWM`) separately from the Python worker. The two measurements describe overlapping processes and are not added together. The ten-second bound interrupts a native decision or an external proof-logging SAT call. The 120-second worker cap bounds all warm-up and measured trials, including work outside the inner solve timer. An interrupted cell reports unresolved, with elapsed time and memory where available. The solver setup measures this specific implementation and toolchain rather than a language-only speed comparison.

## Results

The saved reports contain each warm-up and timed trial, along with input fingerprints, dependency versions, resource limits and unresolved outcomes. [Reference comparison data](../benchmarks/results/reference-panel.json) · [District-strategy data](../benchmarks/results/district-strategies.json)

Measured with CPython 3.12.14, GCC 14.2.0, PySAT 1.9.dev26, NumPy 2.3.5 and Numba 0.65.1 on x86-64 Linux 6.18.64, in a shared container on a Xeon Platinum 8573C. All 39 conclusive cells agreed with the expected decisions above. Each numeric cell gives median verified total in milliseconds / peak Python worker RSS in MiB. The C generator's separate memory use appears below.

| Case | Fraser C | mDAG | QuantPossbl | Local Fraser lazy | Local Fraser eager | Local district lazy | Local district eager |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W | 42.29 / 23.4 | 3.78 / 77.0 | 2.22 / 177.3 | 5.93 / 23.4 | 5.56 / 23.6 | 7.52 / 23.5 | 7.02 / 23.7 |
| W plus `000` | 28.45 / 23.6 | 11.04 / 75.8 | 0.99 / 177.3 | 0.65 / 23.6 | 2.69 / 23.4 | 0.73 / 23.5 | 1.52 / 23.4 |
| Square parity | Unresolved | 470.45 / 93.9 | 27.86 / 178.5 | 13.63 / 23.6 | 1437.06 / 41.4 | 9.56 / 23.6 | 1519.73 / 41.8 |
| Three pairs | 82.69 / 29.1 | 495.94 / 104.3 | 1.35 / 180.3 | 3.70 / 23.6 | 177.96 / 31.7 | 0.66 / 23.5 | 2.47 / 23.9 |
| UC trits | Unsupported | 13.53 / 75.6 | 3.06 / 181.6 | 16.61 / 23.4 | 8.34 / 23.8 | 11.80 / 23.8 | 7.48 / 23.8 |
| Mixed arrow | Unsupported | 4.21 / 79.3 | 1.24 / 178.3 | 3.34 / 23.6 | 2.06 / 23.6 | 1.38 / 23.7 | 0.71 / 23.6 |

Selected phase medians in milliseconds show where the work falls. A dash marks compilation included in `decide`.

| Case | Backend | Compile | Solve with evidence | Separate replay |
| --- | --- | ---: | ---: | ---: |
| W | Fraser C | 20.55 | 6.91 | 11.51 |
| W | mDAG | 1.56 | 1.03 | 0.46 |
| W | QuantPossbl | 0.08 | 1.72 | 0.30 |
| W | Local district lazy | — | 6.67 | 0.95 |
| Square parity | mDAG | 302.71 | 24.73 | 123.14 |
| Square parity | QuantPossbl | 0.11 | 18.82 | 9.52 |
| Square parity | Local Fraser lazy | — | 10.28 | 2.48 |
| Square parity | Local Fraser eager | — | 881.04 | 526.92 |
| Square parity | Local district lazy | — | 7.75 | 2.17 |
| Three pairs | Fraser C | 30.80 | 16.69 | 30.47 |
| Three pairs | mDAG | 389.07 | 77.68 | 12.92 |
| Three pairs | QuantPossbl | 0.07 | 1.16 | 0.16 |
| Three pairs | Local Fraser lazy | — | 2.98 | 0.82 |
| Three pairs | Local district lazy | — | 0.41 | 0.12 |

| C input | CNF variables | CNF clauses | DIMACS bytes | Generator RSS, first measured trial or interrupted trial (KiB) |
| --- | ---: | ---: | ---: | ---: |
| W | 108 | 354 | 4,544 | 740 |
| W plus `000` | 304 | 1,092 | 14,428 | 736 |
| Square parity | 33,024 | 167,944 | 2,839,556 | 928 |
| Three pairs | 4,144 | 29,192 | 421,917 | 784 |

The C square worker reached the 10-second native solve cutoff during its warm-up, at 11.76 seconds total elapsed and 84.0 MiB worker RSS. It generated and parsed the formula, but supplied no checked verdict. Both local lazy modes refuted that support with 128 cuts and a 98-addition RUP certificate, versus 32,768 cuts and 6,023 RUP additions in local eager mode. The public QuantPossblCausInf solver used 1,024 cuts and 304 proof additions. The mDAG adapter loaded 32,800 clauses including the full diagonal and only needed three proof additions. This case shows that formula size and proof size can favor different encodings.

The three-pair product was a targeted check of district compression. The local Fraser grid has 512 worlds and 48 response entries. Its district grid has eight worlds and 12 response entries. Both lazy modes accepted their first SAT table, so the difference directly affects the model scan and separate replay. W and square parity have one district, and both local modes use the same grid there. Millisecond differences on those single-district cases should be read alongside the varying warm-up timings and shared-host load.

The pinned QuantPossblCausInf worker had a first measured warm-up of 644 ms on W with its Numba cache available, then a median of 2.22 ms. Both initialization time and worker RSS matter for a one-off invocation. The local scan selected its Python implementation in these runs. The timing comparisons apply to the tested cases and resource bounds.

## District-blocker comparison

This separate run uses the same six input fingerprints and exact-support question as the main table. It compares three encodings on the compressed district grid with decision sources at commit `59aab4f3e4bb5f07fcf13bc46accb95450bcc31f`. Each of the 18 cells completed with checked evidence. Each time is the median of five trials after one warm-up. The run used CPython 3.12.14 and Glucose4 via PySAT 1.9.dev26 on the same Linux host. NumPy 2.5.5 and Numba 0.68.1 were installed, and the lazy and eager cases selected the Python scanner.

```sh
python benchmarks/bench.py \
  --backend district-lazy --backend district-eager --backend district-blockers \
  --warmups 1 --repeats 5 --timeout 10 --worker-timeout 120 \
  > /tmp/classical-supports-district-blockers.json
```

| Case | Lazy total (ms) | Eager total (ms) | Blockers total (ms) | Blockers replay (ms) | Blockers peak RSS (MiB) | Fiber clauses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W | 4.77 | 8.53 | 8.76 | 2.41 | 24.7 | 140 |
| W plus `000` | 1.23 | 1.39 | 1.82 | 0.36 | 24.7 | 260 |
| Square parity | 14.81 | 1673.48 | 1923.13 | 843.49 | 37.6 | 32,776 |
| Three pairs | 0.65 | 3.22 | 3.24 | 0.35 | 24.2 | 68 |
| UC trits | 11.55 | 8.34 | 7.56 | 2.01 | 24.1 | 150 |
| Mixed arrow | 2.03 | 0.86 | 0.87 | 0.17 | 24.5 | 36 |

Blockers require each forbidden full event to be blocked by at least one district with an empty local fiber at the event's specified parent values. Fiber clause counts include the selector requirements and guarded local constraints, excluding the shared anchor and response-domain clauses. An accepted blocker model verifies the anchors and the emptiness condition on the decoded response table. A blocker refutation is replayed against the regenerated fiber CNF. These checks settle the same complete observational decision as the world-cut encodings. [District-fiber formulation](decision.md)

For three pairs, the blocker representation uses 68 fiber clauses where the district eager strategy uses 448 world cuts. Both district strategies use the eight-world compressed grid. In the square, the single district gives no reduction in the local world product. The blocker proof has 25,287 additions and separate replay takes 843.49 ms. District lazy uses 128 cuts and a 98-addition proof there. Blockers can reduce the formula across districts. On this panel, the smaller formula alone did not make blockers the fastest strategy.

## Witness extraction measurements

On triangle W, a warm integral-cover search at uniform-noise fraction `1/10` took 5.16 ms and separate replay took 0.52 ms. It returned the four-term Spiral cover with exact violation gap `33/8000`. At uniform-noise fraction `199/1000` the two-copy orbit search took 222.94 ms and replay took 122.64 ms. It recovered the six-row inequality with exact unit-budget gap `391481/20000000000`. Its matching dual certifies optimality within the specified search with 95 candidate rows and 144 table orbits. These are two different extraction tasks. The reference SAT decisions in the preceding table do not produce these probability bounds. [Integral cover scope](covers.md) · [Orbit search scope](orbits.md)

The timings are medians of three trials after one warm-up per search, measured with the same Python and SciPy versions as above. With the benchmark environment active, run from the checkout root.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python - <<'PY'
from fractions import Fraction
from pathlib import Path
from statistics import median
from time import perf_counter

from classical_supports.covers import discover_cover, verify_cover
from classical_supports.model import Case
from classical_supports.orbits import discover_orbit_cover, verify_orbit_cover
from classical_supports.probability import noisy_support

case = Case.from_json(Path("examples/triangle-w.json").read_text())
for name, discover, verify in (
    ("Spiral", lambda: discover_cover(case, target=noisy_support(case, Fraction(1, 10))),
     verify_cover),
    ("Orbit", lambda: discover_orbit_cover(case, noise=Fraction(199, 1000)),
     verify_orbit_cover),
):
    discovery, replay = [], []
    for _ in range(4):
        start = perf_counter()
        certificate = discover()
        found = perf_counter()
        assert verify(case, certificate)
        discovery.append((found - start) * 1000)
        replay.append((perf_counter() - found) * 1000)
    print(name, certificate["gap"], median(discovery[1:]), median(replay[1:]))
PY
```
