# Placement-averaged fractional witnesses

The orbit search uses the support to decide the sign of each candidate term and a target distribution to choose its weight. A cylinder is a partial assignment of named outputs on a fixed number of draws per independent source. If its ancestral components fit original-world marginals, its probability is a product of those marginal probabilities. Components with disjoint draws can also be read as a single original-world marginal when their source labels fit a common world. The search includes both interpretations where available. A product is positive on the support when each factor occurs in at least one supported event. Otherwise it vanishes there.

For each candidate interpretation, average its cylinder indicator over independent source-draw relabelings and, by default, support-preserving party automorphisms. Automorphisms preserve the causal graph and outcome cardinalities. They leave outcome **indices** fixed within each party. The corresponding observable products undergo the same party averaging. With an asymmetric target, this still defines a valid constrained search. Set `party_symmetry=False` to search all source-averaged placements without party averaging.

## Exact certificate

Let $A_{ij}$ be the signed number of occurrences of candidate $j$ among the complete deterministic response tables in orbit $i$. The sign is $+1$ for a support-positive product and $-1$ for a support-zero product. Let $g_j$ be its signed, averaged product probability at the target. The search solves

```text
maximize   sum_j g_j x_j
subject to sum_j A_ij x_j <= 0 for each table orbit i
           sum_j x_j <= 1
           x_j >= 0.
```

Counts can stand in for fractions because table-orbit size is a positive scaling of its zero-bound row. The condition certifies the inequality on every deterministic response table. A child with observed parents is evaluated at the realized parent values in that source history. A constraint on a child remains a constraint on the realized child output when the parent is absent from the cylinder. The replay imposes no support exclusions on response-table assignments.

The receipt lists the indexed cylinders, named blocks giving their original-world factorizations, and exact nonnegative weights. The checker rebuilds the response-table orbits, verifies pointwise slack, and reconstructs the reported polynomial. When `optimal` is true, it also rebuilds all candidates and checks a nonnegative budget price $\eta$ and nonnegative table prices $y_i$ with

```text
eta + sum_i A_ij y_i >= g_j for every candidate j.
```

Equality between $\eta$ and the witnessed gap proves optimality for this finite LP and target. The checker uses rational arithmetic and needs the standard library only. SciPy proposes weights during discovery. Bounds on sites, candidate counts, exact enumeration, and elapsed time can give an `unknown` result. The optimizing class grows with the number of draws. A zero optimum concerns the declared finite program. Replay can also take a separate `time_limit` and a mapping of stricter `limits`.

If an exact zero-price dual satisfies $\sum_i |O_i| y_i=1$ and all the column inequalities with equality, the receipt records `dual.matching_distribution`, with `matching_scope` set to `averaged_observable_rows`. It represents a probability distribution with weight $y_i$ on each table in orbit $O_i$. It matches the candidate observables in the specified symmetry scope. In a party-averaged search, this certifies agreement with the averaged target observables.

## Binary triangle examples

Run the search and replay from the checkout root.

```sh
python -m classical_supports orbit examples/triangle-w.json --noise 199/1000 -o /tmp/w-orbit.json
python -S -m classical_supports verify examples/triangle-w.json /tmp/w-orbit.json
python -S -m classical_supports explain examples/triangle-w.json /tmp/w-orbit.json
python -S -m classical_supports evaluate examples/triangle-w.json /tmp/w-orbit.json --noise 1/5
```

With two draws per source, the search finds 95 candidate rows after exact duplicate removal, 144 orbits of 4,096 response tables, and six nonzero weights. At the specified white-noise fraction the gap is exactly $391481/20000000000$, and a matching rational dual proves optimality. Along uniform noise fraction $e$, the recovered inequality has unit-budget gap $(8e^3+75e^2-336e+64)/8640$. Its derivative is strictly negative on $[0,1]$ and its signs bracket a unique root in $(0.199554,0.199555)$. This gives the 19.9554% two-copy W witness.

The exact physical two-qubit distribution near W visibility $1249/2000$ gives a zero optimum. With party averaging disabled, a normalized table distribution matches the 385 distinct source-averaged candidate rows in the two-copy search. The tests reconstruct the physical input in rational arithmetic from the near-W model’s parameters. [Quantum triangle source](https://arxiv.org/abs/2605.00981)
