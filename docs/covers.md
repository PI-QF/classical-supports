# Indexed events and fractional covers

The `witness` command builds a finite system of named evaluations of the graph. A site identifies an observed device and one integer copy label for each independent source in its observed ancestry. Its observed parents use those same labels restricted to their own ancestry. A candidate layout includes all the parent sites it needs.

## From sites to measurable prices

An indexed event specifies outcomes at some of the sites. It has an observed marginal as its probability if one assignment of the original sources' copy labels realizes all those sites, with at most one occurrence of each observed variable. Several such groups can be priced as a product when they use disjoint labeled source draws. For example, a fresh $C$ observation independent of an $AB$ pair gives the price $p_{AB}(11)p_C(1)$. The implementation enumerates all physical factorizations. The same event on independent $A$ and $B$ can have both a two-marginal product price and a joint-marginal price.

A root is obtained from distinct supported full events on independent diagonal runs. Each run may retain a subset of its coordinates. The observable factorization originally chosen for the root is preserved when copy labels are compacted independently at every source. Candidate conclusions have at least one marginal that vanishes on the input support. The generated inequality applies to every classical law on the graph, since the proof tests every admissible deterministic response assignment.

On a parent-closed layout an assignment is admissible precisely when equal local inputs give equal outputs. Local inputs consist of the direct hidden copy labels and the *realized outcomes* of direct observed parents. Every assignment passing these checks defines a consistent partial response function for each device. Arbitrary outputs can fill in unreachable entries. [Indexed model and pool generation](../classical_supports/witness/problem.py)

## Charge a unit, a fraction or a placement average

Write $t$ for an admissible assignment and $r$ for one indexed event. For a single placement, $a_r(t)$ is one when $r$ holds and zero otherwise. For a pooled event, generate all its distinct images $O_r$ under permutations of copy labels within each source that preserve the named layout. Use the fraction of these images that hold,

$$a_r(t)=\frac{1}{|O_r|}\sum_{u\in O_r}{\bf1}\{t\text{ realizes }u\}.$$

The full two-copy triangle permits eight independent relabelings. Different events can have different numbers of distinct images. The event's denominator is its own orbit size. This averaging preserves its probability even if several images can occur together. Only copy labels move. Observed parties and outcome labels keep their identities.

Let $R$ be the root and $r_1,\ldots,r_m$ the support-zero candidates with physical prices $q_1,\ldots,q_m$. A fractional certificate supplies nonnegative rational charges $c_j$ such that

$$\sum_{j=1}^m c_j a_{r_j}(t)\ \ge\ a_R(t)\qquad\text{for every admissible }t.$$

Taking expectations gives $P(R)\le\sum_j c_jq_j$. For a single placement only the assignments realizing the root can have positive demand. In pooled mode the representative root may fail even as another root image holds, so every assignment with positive pooled root count must be tested. If each qualifying assignment realizes two charged events, a charge of $1/2$ per event suffices. The full program lets each event carry its own charge.

A readable proof uses unit charges and a branch tree. Each leaf proves a selected conclusion or a local response contradiction. The search merges equal coverage masks by cost and uses greedy selection with a bounded dynamic program. Its deterministic tie breaker revisits equal costs at a slightly smoothed target. The construction checks the entire tree; bounded search can leave a cheaper tree undiscovered.

## The fitted objective and its certificate

For a supplied target $P$, the `target_gap` goal minimizes $\sum_j c_jq_j(P)$ subject to the pointwise constraints above. For a fixed root its left side is constant, so this maximizes the target gap. With `--goal target_gap --noise 1/10`, the target is the specified mixture of uniform support and uniform noise. An explicit `--target` file supplies the dense joint probabilities in lexicographic order.

The `white_noise` goal fits at one or more trial distributions and compares the **first loss of strict violation** for the resulting inequalities. The verifier substitutes affine marginal probabilities, builds the gap polynomial in exact rational arithmetic and isolates its first zero on $[0,1]$. A zero can end the initial interval of strict violation even if the polynomial later becomes positive again. The default probes are $1/8,1/4,1/2$. Giving `--noise-levels` selects others. A finite probe search certifies each winning crossing and compares the candidates it actually fitted.

The enumeration backend checks all admissible assignments within its table budget. The SAT backend searches for an assignment whose covered fraction is strictly smaller than its root fraction. A final checked refutation excludes every such assignment. When the receipt also proves optimality at the displayed target, it gives nonnegative assignment prices $y_t$ satisfying

$$\sum_t y_t a_{r_j}(t)\le q_j(P)\quad\text{for each }j,
\qquad\sum_t y_t a_R(t)=\sum_j c_jq_j(P).$$

The first inequalities give a lower bound for every feasible cover. Equality establishes the minimum cost for the displayed root, finite pool and fitting target. Other roots, larger copy grids, other observable terms or other trial noise levels define different searches. A witness without this dual certificate still has its coverage checked. A budget-limited `unknown` leaves the existence of a witness open. [Fractional fitting and verification](../classical_supports/witness/fitting.py)

## Choosing the search

| Goal | Quantity or artifact requested |
| --- | --- |
| `readable` | A short verified unit cover with a branch tree. `--from-refutation` uses indexed cuts for complete-event anchors. |
| `target_gap` | A projected-root fractional inequality fitted at an explicit target. |
| `white_noise` | The best initial white-noise tolerance among the candidate inequalities fitted at the selected probes. |
| `anchor_guarantee` | The largest guaranteed forbidden charge under a unit budget for fixed complete-event anchors. |

The default fractional search compacts source labels separately before constructing the layout. It tries the complete smallest grid first when it fits. Its W example uses 12 sites and six-literal conclusions. A single placement has 512 root completions. The pooled case starts from all 4,096 binary site assignments. Larger layouts can exhaust the assignment, clause, candidate or permutation budgets. Search diagnostics record which bounds were reached. A target fit can also be restricted to intact anchors with `--intact-anchors`. [Worked examples and four replayable W thresholds](witnesses.md) · [Full-anchor guarantee and its normalization](weighted.md)
