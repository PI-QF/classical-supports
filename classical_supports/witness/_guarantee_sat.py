"""Exact Boolean counterexample queries for a fixed-anchor weighted Fraser score."""

from fractions import Fraction
from itertools import chain

from .._threshold_sat import Circuit, scoring_scale, solve_or_prove, verify_rup
from ..decision import _tick


def challenge(model, charges, rho, deadline, maximum):
    """Encode existence of an anchored table of score strictly below rho."""
    grid = model.grid
    circuit = Circuit(grid.nvars, grid.axioms(), deadline, maximum)
    occurrence_weights = tuple(c / m for c, m in zip(charges, model.multiplicity, strict=True))
    scale = scoring_scale(chain((rho.denominator,), (w.denominator for w in occurrence_weights)))
    integer_weights = tuple(int(w * scale) for w in occurrence_weights)

    def occurrences():
        for world, offset in model.worlds:
            _tick(deadline)
            for index, event in enumerate(model.forbidden):
                weight = integer_weights[offset + index]
                if weight:
                    yield circuit.conjunction(tuple(-lit for lit in grid.cut(world, event))), weight

    circuit.at_most(occurrences(), int(rho * scale) - 1)
    return circuit.clauses, circuit.variables


def separate(model, charges, rho, deadline, limits):
    """Return an exact counterexample ID or a replayed RUP proof."""
    clauses, variables = challenge(model, charges, rho, deadline, limits["max_clauses"])
    assignment, proof = solve_or_prove(clauses, variables, deadline, limits["max_proof_literals"])
    if assignment is None:
        return None, proof
    index = model.encode(assignment)
    intrinsic = sum((Fraction(n, m) * c for n, m, c in
                     zip(model.counts(index), model.multiplicity, charges, strict=True)), Fraction(0))
    if intrinsic >= rho:
        raise ValueError("weighted SAT and response-table evaluations disagree")
    return index, None


def verify(model, charges, rho, proof, deadline, limits):
    clauses, variables = challenge(model, charges, rho, deadline, limits["max_clauses"])
    return verify_rup(clauses, variables, proof, deadline, limits["max_proof_literals"])
