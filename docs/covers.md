# Projected branch covers

The branch search derives probability inequalities for a classical DAG with independent latent sources, finite observed alphabets and deterministic local responses. A certificate compares the probability of a required event with the sum of probabilities of events that cover it. Each term is an observed marginal or a product of marginals on independent source draws. The inequality then applies to every classical distribution for the graph, including distributions giving positive mass to the support's forbidden events.

```python
from pathlib import Path
from classical_supports.covers import discover_cover, verify_cover
from classical_supports.model import Case
from classical_supports.probability import named_inequality, noisy_support

case = Case.from_json(Path("examples/triangle-w.json").read_text())
result = discover_cover(case, target=noisy_support(case, "1/10"))
assert result["status"] == "witness" and verify_cover(case, result)
print(named_inequality(case, result["inequality"]))
print(result["lhs"], result["rhs"], result["gap"])
```

The default target is uniform on the supplied support. A custom target supplies one exact rational mass per complete observed event in lexicographic alphabet order, with the last variable varying fastest. Pass a list of integers, fraction strings or `Fraction` objects. A witness requires a strictly positive target gap as well as a positive antecedent and vanishing conclusions on the specified support. An `unknown` result means that the bounded search found no such witness. Compatibility has its own decision API.

## Source draws, marginals and directed arrows

The search starts with distinct supported events on separate draws of all sources. It projects each event onto a nonempty selection of its observed coordinates. A named site stores a node and a label for every source in its observed ancestry. When evaluating an observed parent, its site uses the child's labels restricted to the parent's ancestral sources.

To form a branch layout, the search combines the projected antecedent sites with each entire recombined original world available from their labels. For a source absent from the antecedent it uses a single reference draw. It also tries the joint set of these sites when small enough. The search closes each layout under observed parents. Consequently it can compare evaluations of the same response function on equal direct inputs, even when their full ancestral label tuples differ.

A set of outcomes is measurable as an ordinary marginal whenever a single choice of labels for the original sources realizes it. Sets of outcomes using disjoint labeled draws have independent probabilities. For each candidate event, the search considers all ways to group source-connected components into observable marginals. For example, two nodes on independent sources admit both the product of two singleton probabilities and their joint observed marginal; this permits the search to derive an independence inequality directly. A component using inconsistent labels of the same original source cannot be one observable marginal.

## Finding and checking a cover

For each antecedent and layout, enumerate the assignments extending the antecedent. Discard an assignment only if it gives different outputs for the same node, the same direct labeled source inputs and the same observed parent values. The resulting table constraints impose no support zeros. Generate candidate conclusions that agree with the antecedent on shared sites and have at least one observed marginal absent from the supplied support. Each conclusion covers the assignments on which all of its literals hold.

The cost of a conclusion is its rational probability at the target. Two conclusions with identical coverage can have different observable costs. Keep the cheaper one. Equal costs are compared after mixing the target with one tenth of the uniform distribution, which distinguishes decaying terms even at an exact-support target. The set-cover solver first takes a feasible greedy cover, then uses bounded dynamic programming to reduce its cost. It branches on the still-uncovered assignment with the fewest candidate conclusions. Cylinders used on several branches contribute only once.

The receipt lists the antecedent, indexed conclusions, their physical factorizations and a branching proof. A decision node gives the observed variable and its ancestral source draw labels. Its children follow integer outcomes in ascending order. A leaf either identifies an implied conclusion or lists two assigned sites that disagree on identical direct inputs. Such a disagreement is impossible for a deterministic response. Replay checks every child, identifies each factorization from the graph, regenerates the observable inequality, and recomputes the exact target probabilities. Branch assumptions establish which conclusion holds; the charged probability of that conclusion is unconditional.

`search="first"` stops at the first verified positive gap. `search="best"` returns the largest gap among covers the bounded search obtains. Every receipt states the limited scope. Search diagnostics describe runtime exploration and are separate from the independently checked mathematical proof. Increasing a budget can expose a new antecedent, a new layout or a cheaper cover. No receipt asserts global optimality. The default integer-cover search covers one antecedent at a time. The optional weighted search optimizes complete forbidden placements for a fixed anchor set.

| Option | Default | Search bound |
| --- | ---: | --- |
| `max_anchors` | 3 | distinct positive worlds |
| `max_root_literals` | 3 | total retained anchor outputs |
| `max_roots` | 90 | antecedents, with a quota by anchor count |
| `max_proposals` | 10,000 | projected root candidates examined, including duplicates |
| `max_worlds` | 32 | recombined source tuples per antecedent |
| `max_layout_sites` | 9 | named outputs including directed predecessors |
| `max_layouts` | 180 | attempted antecedent/layout pairs |
| `max_assignments` | 512 | possible completions before functional consistency |
| `max_cylinder` | 4 | literals per candidate conclusion |
| `max_candidates` | 3,000 | conclusion assignments examined per layout |
| `max_interpretations` | 6,000 | candidate factorizations examined per layout |
| `max_states` | 200 | dynamic-programming states per cover |
| `max_outcomes` | 65,536 | joint observed outcomes for dense scoring |

The exact set-cover search is attempted for fewer than 500 consistent completions. Above that limit the greedy cover remains available. The layout and root generators are deliberately finite and do not enumerate all inflations at a given order.

## Triangle W benchmark

From the three events of W the default procedure chooses the three independently sampled one-valued outputs. It recovers

```text
pA(1) pB(1) pC(1) ≤ pAB(11) pC(1) + pBC(11) pA(1) + pAC(11) pB(1) + pABC(000).
```

This is the observable form of the Spiral bound. For uniform W mixed with a fraction e of uniform noise, its gap is (e³ − 21e² − 69e + 8)/216. It is positive below the unique root 0.1121354831… in [0,1]. At e = 1/10 the exact gap is 33/8000. The search takes the graph, support and target as inputs. Its layout, pivot, forbidden marginals and independent singleton extensions are discovered from those inputs. The independent-bits and instrumental examples use the same search; the latter requires a leaf that compares identical local inputs in different ancestral worlds. [Wolfe, Spekkens and Fritz, Eqs. (40)–(43) and (63)–(64)](https://arxiv.org/abs/1609.00672)
