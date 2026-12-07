# Weighted full-anchor witnesses

A Fraser obstruction identifies complete supported outcomes that cannot occur on different diagonal runs without a forbidden outcome on some recombination. The weighted program chooses how much to charge for each forbidden outcome and off-diagonal label pattern. It works with the observed arrows, independent sources, and finite integer outcome alphabets in the [case format](format.md).

## Build a witness

Install the optional numerical optimizer with `python -m pip install -e '.[witness]'`. From the repository root:

~~~sh
classical-supports weighted examples/triangle-w.json -o triangle-w-weighted-proof.json
classical-supports verify examples/triangle-w.json triangle-w-weighted-proof.json
classical-supports evaluate examples/triangle-w.json triangle-w-weighted-proof.json --noise 1/20
~~~

The CLI uses the entire support as anchors. The equivalent Python workflow also exposes a subset option.

~~~python
import json
from pathlib import Path

from classical_supports.model import Case
from classical_supports.probability import evaluate_inequality, named_inequality, noisy_support
from classical_supports.weighted import discover_weighted_cover, verify_weighted_cover

case = Case.from_json(Path("examples/triangle-w.json").read_text())
certificate = discover_weighted_cover(case)
assert certificate["status"] == "witness"
assert certificate["rho"] == "2/57"
assert certificate["optimal"]
assert verify_weighted_cover(case, certificate)

print(named_inequality(case, certificate["inequality"]))
print(evaluate_inequality(case, certificate["inequality"], noisy_support(case, "1/20")))
Path("triangle-w-weighted-proof.json").write_text(json.dumps(certificate, indent=2) + "\n")
~~~

By default, all support events serve as anchors. Pass `anchors=` with a list of distinct encoded events to fix a subset. The routine orders the list canonically and leaves every event in the original support allowed on recombinations. To find a smaller refuting subset, run the [anchor search](../classical_supports/anchors.py) and pass its refutation's `required` events. Pass `forbidden=` with distinct full outcomes outside the support to restrict the charged rows. A reported `unknown` may carry an `avoiding_table` that realizes the selected anchors and avoids all selected forbidden occurrences. The helper `verify_weighted_avoidance` checks that table independently.

## Count occurrences and optimize the budget

Let $k$ be the number of distinct anchors and let $\mathcal T$ be the deterministic response tables fixed to those anchor outcomes on the $k$ diagonals. In the off-diagonal world $(2,0,2)$, the pattern of equal source labels is $(0,1,0)$. A common permutation of all the labels gives other worlds in the same group $G$. If the pattern uses $b$ distinct labels, its group has size $m_G=k!/(k-b)!$.

For each group $G$ and complete forbidden outcome $f$, count the fraction of its worlds realizing $f$ on table $t$:
$$
 a_{Gf,t}=\frac{\#\{\text{worlds in }G\text{ giving }f\text{ on }t\}}{m_G}.
$$
Nonnegative charges $c_{Gf}$ have total budget at most one. The optimizer maximizes $\rho$ subject to
$$
 \sum_{G,f}c_{Gf}a_{Gf,t}\ge\rho\qquad (t\in\mathcal T).
$$
The original distribution supplies the same probability $p(f)$ at every unconditioned world. The unordered anchor event has probability $k!\prod_j p(e_j)$, since the $k!$ distinct orders use independent diagonal runs. The guaranteed cost is the same under a common label permutation. Taking expectations gives
$$
 k!\rho\prod_j p(e_j)\le\sum_{G,f}c_{Gf}p(f).
$$
The certificate divides both sides by $k!\rho$. This normalization uses fractions of placements in the budget and sums group charges by observed outcome only after the proof.

On W, three sources with three labels give nine local response entries per party. Three diagonal responses per party are fixed, leaving eighteen binary entries and $2^{18}$ anchored tables. One optimal charge assignment yields
$$
 p_{100}p_{010}p_{001}\le\tfrac34p_{000}+p_{011}+p_{101}+p_{110}+p_{111}.
$$
With uniform W mixed with a fraction $\epsilon$ of uniform noise on eight outcomes, the left side is $((1-\epsilon)/3+\epsilon/8)^3$ and the right side is $19\epsilon/32$. At $\epsilon=1/20$ the left side is $(31/96)^3$ and the right side is $19/640$, giving a strict violation. The inequality is violated strictly below its crossing at $\epsilon\simeq0.05604962$ on this family. This is an optimum for the selected full anchors and groups of complete forbidden outcomes. Projected antecedents and marginal products give different optimization problems.

## Replay and limits

A weighted certificate records the positive charges, the guaranteed charge $\rho$, the case fingerprint, the anchors, and the normalized observable inequality. Replay reconstructs the observable inequality from those charges and checks the guaranteed charge with exact integer arithmetic. Older version-1 enumeration receipts remain replayable.

An optimum additionally has a rational probability mixture of anchored tables for which every row mean is at most $\rho$. Any admissible charge vector has mean charge at most $\rho$ on this mixture, so its minimum over tables is also at most $\rho$. Replay recomputes each mixture table and checks this separate bound. A table is encoded by its mixed-radix index in the free response slots after fixing the diagonals.

SciPy proposes charges and table weights by solving on a subset of table-count profiles, then adding profiles that cost less than the proposed floor. Without SciPy, discovery checks an equal charge for each indexed forbidden occurrence. A positive floor with an unavailable exact upper certificate is returned with `optimal: false`.

- The default `backend="enumerate"` checks every anchored table. NumPy accelerates batching when available. `max_tables` and `max_matrix_entries` cap that enumeration. The default table limit of 262,144 includes the W example.
- `backend="sat"` searches for a table whose exact charge falls strictly below the proposed guarantee. PySAT solves a Boolean circuit for that integer threshold. A refutation in reverse unit propagation (RUP) establishes that no such table exists. Replay reconstructs the circuit and checks the proof with the standard library. Set `max_iterations`, `max_clauses`, and `max_proof_literals` to bound this backend.
- `backend="auto"` uses enumeration within its limits and otherwise tries the SAT backend.

Both paths enforce `max_worlds`, `max_entries`, and `max_rows`. The optional `time_limit` gives a wall-time budget in seconds, checked during search and replay. A previously verified witness remains available if coefficient optimization reaches a limit.


For larger anchored table spaces the SAT backend can accelerate coefficient discovery with a deterministic local search. It solves the current finite LP, samples response tables, and tries changing individual response entries to reduce the proposed score. It recomputes exact occurrence counts for each newly selected table before adding it to the LP. The search accepts mixed outcome cardinalities and directed edges. It skips the packed search when the free responses exceed 62 bits or the temporary arrays exceed their bounds. The same exact SAT challenge certifies the final guarantee and the rational table mixture certifies optimality.

For binary square 361, conditioning on `0001`, `0010` and `1100` leaves 24 free response bits and 16,777,216 tables. A fresh SAT run recovered the fixed-anchor optimum `25/1356` in 4.7 seconds and a separate receipt replay took 3.3 seconds on the development machine. A binary W smoke test recovered `2/57` in 0.7 seconds. The regression checks the rational optimum and receipt replay independently of timing. [Square check](../tests/test_weighted_search.py)
