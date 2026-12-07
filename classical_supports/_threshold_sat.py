"""Deterministic CNF gates, integer thresholds and RUP certificates for cover scores."""
from math import gcd, lcm

from ._decision_rup import RupChecker, split_proof
from .decision import _Limit, _solve, _tick


def scoring_scale(denominators):
    scale = 1
    for denominator in denominators:
        scale = lcm(scale, denominator)
        if scale.bit_length() > 512:
            raise _Limit("exact scoring denominator limit")
    return scale


class Circuit:
    def __init__(self, inputs, axioms, deadline, maximum):
        self.deadline = deadline
        self.maximum = maximum
        self.true = self.variables = inputs + 1
        self.clauses = []
        self.fixed = set()
        self._gates = {}
        for clause in axioms:
            _tick(deadline)
            self.append(*clause)
            if len(clause) == 1:
                self.fixed.add(clause[0])
        self.append(self.true)

    def append(self, *literals):
        if len(self.clauses) >= self.maximum:
            raise _Limit("weighted SAT clause limit")
        self.clauses.append(list(literals))

    def conjunction(self, literals):
        if literals in self._gates:
            return self._gates[literals]
        fixed, true = self.fixed, self.true
        if -true in literals or any(-v in fixed for v in literals):
            result = -true
        else:
            args = tuple(dict.fromkeys(v for v in literals if v != true and v not in fixed))
            if len(args) <= 1:
                result = args[0] if args else true
            elif set(args).intersection(-v for v in args):
                result = -true
            else:
                self.variables += 1
                result = self.variables
                for arg in args:
                    self.append(-result, arg)
                self.append(result, *(-arg for arg in args))
        self._gates[literals] = result
        return result

    def both(self, *values):
        return self.conjunction(values)

    def either(self, *values):
        return -self.both(*(-v for v in values))

    def xor(self, a, b):
        return self.either(self.both(a, -b), self.both(-a, b))

    def at_most(self, occurrences, bound):
        """Require a sum of nonnegative integer weights on literals to be <= bound."""
        terms = {}
        for term, weight in occurrences:
            if weight < 0:
                raise ValueError("negative occurrence weight")
            if not weight:
                continue
            if term == self.true:
                bound -= weight
            elif term != -self.true:
                terms[term] = terms.get(term, 0) + weight
        common = gcd(*terms.values()) or 1
        bound //= common
        weights = [(lit, weight // common) for lit, weight in terms.items()]
        maximum_score = sum(weight for _, weight in weights)
        if bound < 0:
            self.append()
        elif bound < maximum_score and bound < 64:
            # Track each threshold from one through bound+1.
            above = [-self.true] * (bound + 1)
            for lit, weight in weights:
                _tick(self.deadline)
                above = [self.either(old, self.both(lit, above[i - weight] if i >= weight else self.true))
                         for i, old in enumerate(above)]
            self.append(-above[-1])
        elif bound < maximum_score:
            bits = [-self.true] * maximum_score.bit_length()
            for lit, weight in weights:
                _tick(self.deadline)
                carry = -self.true
                for i, a in enumerate(bits):
                    b = lit if weight & (1 << i) else -self.true
                    if b == carry == -self.true:
                        continue
                    partial = self.xor(a, b)
                    bits[i] = self.xor(partial, carry)
                    carry = self.either(self.both(a, b), self.both(partial, carry))
            accepted = self.true
            for i, bit in enumerate(bits):
                accepted = self.either(-bit, accepted) if bound & (1 << i) else self.both(-bit, accepted)
            self.append(accepted)


def verify_rup(clauses, variables, proof, deadline, maximum):
    if type(proof) is not list or not proof or proof[-1] != [] or len(proof) > maximum:
        return False
    checker = RupChecker(variables)
    for clause in clauses:
        _tick(deadline)
        checker.add(clause)
    remaining = maximum
    for clause in proof:
        _tick(deadline)
        if type(clause) is not list:
            return False
        remaining -= len(clause) + 1
        if remaining < 0 or not all(type(lit) is int and 1 <= abs(lit) <= variables for lit in clause):
            return False
        if not checker.accepts(clause):
            return False
        checker.add(clause)
    return True


def solve_or_prove(clauses, variables, deadline, maximum):
    """Return a model or a checked RUP refutation of the supplied CNF."""
    from pysat.solvers import Glucose4

    with Glucose4(bootstrap_with=clauses, with_proof=True) as solver:
        if _solve(solver, deadline):
            return solver.get_model(), None
        proof = []
        remaining = maximum
        for line in solver.get_proof():
            _tick(deadline)
            if line.startswith("d "):
                continue
            values = [int(x) for x in line.split()]
            if not values or values[-1]:
                raise ValueError("malformed native SAT proof")
            remaining -= len(values)
            if remaining < 0:
                raise _Limit("weighted SAT proof literal limit")
            proof.append(values[:-1])
    if not proof or proof[-1]:
        proof.append([])
    if not verify_rup(clauses, variables, proof, deadline, maximum):
        proof = split_proof(clauses, variables, maximum, check=lambda: _tick(deadline),
                            limit_error=lambda: _Limit("weighted SAT proof literal limit"))
    return None, proof
