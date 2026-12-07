"""Compare strict cover challenges on every small realised directed assignment."""
from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from time import monotonic
import json
import subprocess
import sys

import pytest
from pysat.solvers import Glucose4

from classical_supports import Case
from classical_supports.witness.layout import Layout
from classical_supports.decision import _Limit
from classical_supports.witness.problem import build_problem
from classical_supports.witness.separation import _challenge, _outcome, separate, verify


def directed_problem(placements):
    case = Case.from_graph(("X", "Y"), cardinalities=(2, 3), arrows=(("X", "Y"),),
                           events=[(0, 0), (1, 2)])
    layout = Layout(case)
    worlds = ((0, 0), (1, 0))
    sites = [layout.site(i, world) for world in worlds for i in range(2)]
    return build_problem(case, ((sites[0], 0),), sites, placements)


@pytest.mark.parametrize("placements", ["single", "pooled"])
@pytest.mark.parametrize("large", [False, True])
def test_challenge_on_every_site_bit_pattern(placements, large):
    problem = directed_problem(placements)
    supported = set(problem.cells())
    # A variable's values agree on equal realised inputs. Direct Y labels
    # coincide, while X outputs can differ in its two evaluations.
    assert len(supported) < (18 if placements == "single" else 36)
    raw = [(2**71 + 3*j + 1 if large else j + 1) for j in range(len(problem.rows))]
    charges = tuple(F(x, sum(raw) + 1) for x in raw)
    rho = F(1, 3)
    circuit, bits = _challenge(problem, charges, rho, None, 500_000)
    with Glucose4(bootstrap_with=circuit.clauses) as solver:
        for values in product(*(range(1 << len(word)) for word in bits)):
            literals = [x for b, v in zip(bits, values) for x in _outcome(b, v)]
            lhs = rho * problem.counts(problem.root, values) / len(problem.root.images)
            rhs = sum(c * problem.counts(row, values)/len(row.images) for c, row in zip(charges, problem.rows))
            assert solver.solve(assumptions=literals) == (values in supported and lhs > rhs)


def test_unfixed_pooled_root_and_strict_ties():
    problem = directed_problem("pooled")
    zeros = (F(0),)*len(problem.rows)
    circuit, bits = _challenge(problem, zeros, F(1), None, 500_000)
    # Only the *other* root image occurs on this cell.
    first = dict(problem.root.images[0])
    values = next(v for v in problem.cells() if not all(v[i] == x for i, x in first.items())
                  and problem.counts(problem.root, v))
    with Glucose4(bootstrap_with=circuit.clauses) as solver:
        assert solver.solve(assumptions=[x for b, v in zip(bits, values) for x in _outcome(b, v)])
    counter, proof = separate(problem, zeros)
    assert proof is None and counter in set(problem.cells()) and problem.counts(problem.root, counter)
    # Same cylinder on each side, but test with split rational charges.
    tied = replace(problem, rows=(problem.root, problem.root))
    coeffs = [F(43, 71), F(28, 71)]
    counter, proof = separate(tied, coeffs)
    assert counter is None and verify(tied, coeffs, proof)
    assert not verify(tied, [F(42, 71), F(28, 71)], proof)
    assert not verify(tied, coeffs, [[True], []])
    assert not verify(tied, coeffs, proof, deadline=monotonic()-1)
    assert not verify(tied, coeffs, proof, max_clauses=1)
    with pytest.raises(_Limit):
        separate(tied, coeffs, deadline=monotonic()-1)
    with pytest.raises(_Limit):
        separate(tied, [F(1, 1 << 600), F(0)])

def test_replay_without_solver_or_optimizer():
    problem = directed_problem("pooled")
    tied = replace(problem, rows=(problem.root,))
    _, proof = separate(tied, [1])
    script = """
import json, sys
from dataclasses import replace
from classical_supports import Case
from classical_supports.witness.layout import Layout
from classical_supports.witness.problem import build_problem
from classical_supports.witness.separation import verify
case = Case.from_graph(("X", "Y"), cardinalities=(2, 3), arrows=(("X", "Y"),), events=[(0, 0), (1, 2)])
layout = Layout(case)
sites = [layout.site(i, world) for world in ((0, 0), (1, 0)) for i in range(2)]
p = build_problem(case, ((sites[0], 0),), sites, "pooled")
assert verify(replace(p, rows=(p.root,)), [1], json.load(sys.stdin))
assert all(name not in sys.modules for name in ("scipy", "numpy", "pysat"))
"""
    subprocess.run([sys.executable, "-S", "-c", script], input=json.dumps(proof), text=True, check=True)


def test_split_tree_reserves_rup_budget_before_following_deep_free_variables():
    from classical_supports._decision_rup import split_proof
    # Variables 1..50 are free. The contradiction lives at the last two.
    clauses = [[a, b] for a in (51, -51) for b in (52, -52)]
    calls = []
    with pytest.raises(_Limit, match="split size"):
        split_proof(clauses, 52, 4, check=lambda: calls.append(None), limit_error=lambda: _Limit("split size"))
    assert len(calls) == len(clauses) + 1
