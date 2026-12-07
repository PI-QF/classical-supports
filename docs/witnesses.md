# From a Boolean obstruction to an observed inequality

Suppose a response table is required to produce each event in a set of anchors, on separate draws of the hidden sources. A SAT refutation says that some recombination must then produce a forbidden event. To convert this into an inequality, specify the actual draws, prove an implication on those draws, and take probabilities. The probability of a branch conclusion can involve observations that were never a complete event in the original SAT formula.

## Start with the indexed SAT cuts

Run `decide(case, mode="fraser", minimize_cuts=True)` for an indexed refutation, then pass it to `cover_from_refutation`. Alternatively, `discover_anchor_cover` tries smaller subsets of occurring events while keeping the original allowed support fixed. A positive assignment to a subset can be compatible even if the full support is impossible.

With $k$ distinct full-event anchors, a diagonal in a fixed order has probability $\prod_j p(e_j)$. The $k!$ placements obtained by a common permutation of their labels are disjoint. For each placement, at least one forbidden indexed cut of the refutation must hold. Pool the placements before taking a union bound. A cut's vector of source labels has an equality pattern; if it uses $d$ distinct labels, its orbit has size $k!/(k-d)!$. Charge each distinct pair of forbidden outcome and equality pattern once, with coefficient $1/(k-d)!$ after division by $k!$. Diagonal cuts can be discarded because each diagonal is already required to produce an allowed anchor. Validity follows by replaying the indexed proof and counting placements, even if the display has different coefficients for different forbidden events.

If the certificate uses the entire off-diagonal grid the common bound is $(k^m-k)/k!$, with $m$ the number of independently recombined sources. Fraser uses $k$ labels per source when there are $k$ anchors. The number of sources is determined by the graph. Triangle W has $m=k=3$ and the coefficient is four. An independently certified unit-coefficient inequality with the same antecedent and forbidden terms is stronger there. Applying a unit charge to a collection of distinct placements requires its own proof.

The `weighted` search keeps the full-event antecedent and optimizes charges for forbidden complete outcomes. It can improve coefficients, but its admissible terms already prescribe which marginals appear. Two more examples show where the greater gain comes from.

## Independent bits: erase two anchor literals

In [independent-bits.json](../examples/independent-bits.json), the proposed support contains 00 and 11. Write the devices as $A(X)$ and $B(Y)$ with independent draws. The full anchors fix $A(X_0)=B(Y_0)=0$ and $A(X_1)=B(Y_1)=1$. The recombination $(X_0,Y_1)$ already gives 01 using just one literal from each anchor. The resulting inequality is

$$ p_A(0)p_B(1) \le p_{AB}(01). $$

Independent bits satisfy equality. The target assigning one half to each diagonal event gives a gap of $1/4$. After mixing with uniform noise of fraction $e$, the gap is $(1-e)/4$. By symmetry the search may print the companion event 10. Run `classical-supports cover examples/independent-bits.json` to inspect the selected placement.

## Instrumental graph: backtrack on a response with an observed parent

In [instrumental.json](../examples/instrumental.json), $X$ has independent private randomness, $A$ reads $X$ and the shared source $U$, and $B$ reads $A$ and $U$. If two runs use the same $U$ and produce the same $A$, the two values of $B$ must agree. If their $A$ values differ, the equality of $U$ alone cannot eliminate that branch. The search tracks the parent outcome in each run, even when the antecedent omits that parent.

```sh
classical-supports cover examples/instrumental.json -o instrument.json
classical-supports explain examples/instrumental.json instrument.json
```

At a split, take each possible outcome in the declared alphabet. A leaf either identifies a conjunction already forced by that path or shows two incompatible responses at the same local inputs. The checker replays all children. The conclusion probabilities use the unconditional observed law. Conditioning the hidden sources on the split could introduce dependencies that break a proposed factorization.

## Triangle W: shorten a root and extend its conclusions

W has support $100,010,001$. Use three independent runs, retaining only the one-valued output from each. Write $P=A(X_a,Z_a)$, $Q=B(X_b,Y_b)$ and $R=C(Y_c,Z_c)$. Pick the recombined triangle $D=A(X_a,Z_c)$, $E=B(X_a,Y_b)$, $F=C(Y_b,Z_c)$. The projected root $P=Q=R=1$ has probability $p_A(1)p_B(1)p_C(1)$. A case split on its central triangle gives four leaves:

| Condition | Conclusion on that branch | Unconditional price |
| --- | --- | --- |
| $D=1$ | $D=R=Q=1$ | $p_{AC}(11)p_B(1)$ |
| $D=0,E=1$ | $E=P=R=1$ | $p_{AB}(11)p_C(1)$ |
| $D=E=0,F=1$ | $F=Q=P=1$ | $p_{BC}(11)p_A(1)$ |
| $D=E=F=0$ | $D=E=F=0$ | $p_{ABC}(000)$ |

In the first leaf, $D$ and $R$ share $Z_c$ exactly as in an observed $AC$ pair. $Q$ uses independent draws, and its value is already known from the root. Including it reduces the price of that leaf. The same argument applies to the other nonzero leaves. This gives the Spiral inequality printed in the README. The generated proof can choose equivalent labels or split orders. [Inflation paper, Example 6 and the possibilistic derivation](https://arxiv.org/abs/1609.00672)

At 10% white noise the projected cover gives a positive gap of $33/8000$. To go farther, the order-two orbit search can give positive and forbidden cylinders fractional weights, pool many placements and enforce the inequality on all 4,096 indexed tables. The resulting W witness has gap $(8e^3+75e^2-336e+64)/8640$ along the uniform-noise line. Its first zero is near $0.1995542$. A small reported gap under a unit coefficient budget can have a higher noise threshold than a larger gap in a differently normalized inequality. Evaluate candidate inequalities on the same noise family to compare them.

## Where the backtracking lives

[decision.py](../classical_supports/decision.py) calls native Glucose4 through PySAT. Its model or RUP proof suffices to decide the support. Solver literals encode response bits and can also encode district blockers. Their learned-clause history alone does not identify the cheapest observable marginal. [covers.py](../classical_supports/covers.py) and [_cover_search.py](../classical_supports/_cover_search.py) implement a separate search over named physical events. They project anchors, form layouts, price legal factorizations, select a covering family and construct the case-split tree. This is new package code, with no modification to mDAG-analysis and no dependency on a custom CDCL solver. [orbits.py](../classical_supports/orbits.py) adds a different certificate for simultaneous placements. Exact pointwise and dual checks establish the scope of any optimum.

## An actual quantum violation

In the Bell graph, independent settings $X,Y$ select the two measurements and a shared source supplies the systems measured by $A,B$. Run `python -m examples.bell_hardy --discover` to regenerate the proof from the support of a two-qubit Hardy experiment. The complete outcome 0000 has positive probability, while 0100, 1000 and 1111 have zero probability. The full-event anchor search already obtains a strict gap of $1/576$ on the pure state. The order-two optimization additionally finds a witness with a strict gap of $5/12288$ at $1/32$ depolarizing noise. At that noise level each of the sixteen events has positive probability. The same support is attainable classically, so the quantitative witness supplies information that a support verdict alone cannot recover. [Exact quantum model and measurements](bell-hardy.md)
