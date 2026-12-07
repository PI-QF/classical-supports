"""Boolean separation for weighted covers on finite named-site layouts.

A counterexample satisfies deterministic response consistency and has strictly
larger average root demand than weighted average occurrence capacity.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import chain, combinations

from .._threshold_sat import Circuit, scoring_scale, solve_or_prove, verify_rup
from ..decision import _Limit, _tick
from ..probability import rational


def _weights(charges, rho, n):
    def weight(x):
        if type(x) not in (int, Fraction, str) or (type(x) is str and len(x) > 512):
            raise ValueError("expected a nonnegative rational weight")
        f = rational(x)
        if f < 0:
            raise ValueError("expected a nonnegative rational weight")
        if f.numerator.bit_length() > 512 or f.denominator.bit_length() > 512:
            raise _Limit("exact scoring weight limit")
        return f
    if len(charges) != n:
        raise ValueError("expected one weight per consequence row")
    return tuple(map(weight, charges)), weight(rho)


def _budget(clauses, proof):
    if type(clauses) is not int or not 1 <= clauses <= 2_000_000:
        raise ValueError("max_clauses must be between 1 and 2000000")
    if type(proof) is not int or not 1 <= proof <= 10_000_000:
        raise ValueError("max_proof_literals must be between 1 and 10000000")


def _outcome(bits, value):
    return tuple(bit if value >> j & 1 else -bit for j, bit in enumerate(bits))


def _axioms(problem, bits):
    if problem.placements == "single":
        # A violation with nonnegative charges requires the single antecedent.
        (image,) = problem.root.images
        for site, value in image:
            for literal in _outcome(bits[site], value):
                yield [literal]


def _consistency(problem, bits, circuit, deadline):
    groups = defaultdict(list)
    for i, (site, draws) in enumerate(zip(problem.sites, problem.direct_inputs, strict=True)):
        groups[site[0], draws].append(i)
    for group in groups.values():
        for left, right in combinations(group, 2):
            _tick(deadline)
            parents = zip(problem.parent_indices[left], problem.parent_indices[right], strict=True)
            matches = tuple(-circuit.xor(a, b) for p, q in parents if p != q
                            for a, b in zip(bits[p], bits[q], strict=True))
            guard = circuit.conjunction(matches)
            if guard == -circuit.true:
                continue
            condition = () if guard == circuit.true else (-guard,)
            for a, b in zip(bits[left], bits[right], strict=True):
                circuit.append(*condition, -a, b)
                circuit.append(*condition, a, -b)


def _challenge(problem, charges, rho, deadline, maximum):
    _tick(deadline)
    bits = []
    total = 0
    for card in problem.site_cards:
        width = (card-1).bit_length()
        if total+width > maximum:
            raise _Limit("site variable limit")
        bits.append(tuple(range(total+1, total+width+1)))
        total += width
    circuit = Circuit(total, _axioms(problem, bits), deadline, maximum)
    # Compare each encoded value to the cardinality bound in linear space.
    for card, word in zip(problem.site_cards, bits, strict=True):
        if card == 1 << len(word):
            continue
        allowed = circuit.true
        upper = card-1
        for j, bit in enumerate(word):
            _tick(deadline)
            allowed = circuit.either(-bit, allowed) if upper >> j & 1 else circuit.both(-bit, allowed)
        circuit.append(allowed)
    _consistency(problem, bits, circuit, deadline)
    # Add rho * (1 - mean(root)) to both sides of the strict comparison.
    # This uses nonnegative weights even when the root has multiple placements.
    demand = rho / len(problem.root.images)
    capacities = tuple(c / len(row.images) for c, row in zip(charges, problem.rows, strict=True))
    scale = scoring_scale(chain((rho.denominator, demand.denominator), (v.denominator for v in capacities)))

    def occurrences(row, weight, sign):
        if weight:
            amount = int(weight * scale)
            for image in row.images:
                _tick(deadline)
                literals = tuple(lit for site, val in image for lit in _outcome(bits[site], val))
                yield sign * circuit.conjunction(literals), amount

    def terms():
        yield from occurrences(problem.root, demand, -1)
        for row, capacity in zip(problem.rows, capacities, strict=True):
            yield from occurrences(row, capacity, 1)

    circuit.at_most(terms(), int(rho * scale) - 1)
    return circuit, bits


def separate(problem, charges, rho=1, *, deadline=None, max_clauses=500_000, max_proof_literals=2_000_000):
    """Return (counterexample values, None) or (None, replayed RUP proof).

    The proposed inequality is rho times the root mean <= the weighted sum
    of row means. Bounds raise _Limit. The deadline is an absolute monotonic time.
    """
    _budget(max_clauses, max_proof_literals)
    charges, rho = _weights(charges, rho, len(problem.rows))
    circuit, bits = _challenge(problem, charges, rho, deadline, max_clauses)
    model, proof = solve_or_prove(circuit.clauses, circuit.variables, deadline, max_proof_literals)
    if model is None:
        return None, proof
    positive = {lit for lit in model if lit > 0}
    values = tuple(sum((bit in positive) << i for i, bit in enumerate(word)) for word in bits)
    if not problem.valid_cell(values):
        raise RuntimeError("weighted SAT returned an inconsistent site assignment")
    lhs = rho * problem.counts(problem.root, values) / len(problem.root.images)
    rhs = sum(c * problem.counts(row, values) / len(row.images) for c, row in zip(charges, problem.rows, strict=True))
    if lhs <= rhs:
        raise RuntimeError("weighted SAT and named-site occurrence scores disagree")
    return values, None


def verify(problem, charges, proof, rho=1, *, deadline=None, max_clauses=500_000, max_proof_literals=2_000_000):
    """Rebuild the integer threshold circuit and check its RUP proof without PySAT."""
    try:
        _budget(max_clauses, max_proof_literals)
        if type(proof) is not list or not proof or len(proof) > max_proof_literals or proof[-1] != []:
            return False
        charges, rho = _weights(charges, rho, len(problem.rows))
        circuit, _ = _challenge(problem, charges, rho, deadline, max_clauses)
        return verify_rup(circuit.clauses, circuit.variables, proof, deadline, max_proof_literals)
    except (_Limit, TypeError, ValueError, ZeroDivisionError, OverflowError, MemoryError):
        return False
