"""Exact evaluation of certificates on observed probability distributions."""

from fractions import Fraction
from itertools import product
from math import prod
import re
import sys


def rational(value):
    """Parse a rational without silently rounding a binary float."""
    if type(value) not in (int, str, Fraction):
        raise ValueError("probabilities must be integers, rational strings, or Fraction objects")
    if type(value) is str and ("e" in value.lower()):
        # Fraction expands scientific notation to an integer power of ten.
        # Apply the interpreter's decimal conversion limit before expansion.
        exponent = re.search(r"[eE]([+-]?[0-9_]+)\s*$", value)
        limit = sys.get_int_max_str_digits()
        if exponent and limit and abs(int(exponent.group(1))) > limit:
            raise ValueError("decimal exponent exceeds Python's integer conversion limit")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise ValueError(f"invalid rational value {value!r}") from error


def distribution(case, values):
    """Dense probabilities in declared alphabet order, last variable fastest."""
    if not isinstance(values, (list, tuple)) or len(values) != prod(case.cards):
        raise ValueError("target must supply one probability for every complete outcome")
    p = tuple(rational(x) for x in values)
    if min(p) < 0 or sum(p) != 1:
        raise ValueError("target must have nonnegative probabilities summing exactly to one")
    return p


def noisy_support(case, noise):
    """Mix the uniform distribution on the support with uniform white noise."""
    epsilon = rational(noise)
    if not 0 <= epsilon <= 1:
        raise ValueError("noise fraction must lie in [0,1]")
    count = prod(case.cards)
    baseline = epsilon / count
    wanted = (1 - epsilon) / len(case.events)
    support = set(case.events)
    return tuple(baseline + (wanted if event in support else 0)
                 for event in product(*(range(d) for d in case.cards)))


def evaluate_inequality(case, inequality, target):
    """Return lhs, rhs and lhs minus rhs for a verified observable inequality."""
    p = distribution(case, target)
    weights = [(e, w) for e, w in zip(product(*(range(d) for d in case.cards)), p) if w]
    marginals = {}

    def marginal(pattern):
        key = tuple(map(tuple, pattern))
        if key not in marginals:
            marginals[key] = sum((w for e, w in weights if all(e[v] == a for v, a in key)), Fraction())
        return marginals[key]

    def side(terms):
        return sum((rational(c) * prod(marginal(f) for f in factors)
                    for c, factors in terms), Fraction())

    lhs = side(inequality["lhs"])
    rhs = side(inequality["rhs"])
    return lhs, rhs, lhs - rhs


def named_inequality(case, inequality):
    """Replace numeric variable and outcome codes with their original names."""
    return {
        side: [{"coefficient": c, "factors": [
            {case.variables[v]: case.alphabets[v][a] for v, a in factor}
            for factor in factors
        ]} for c, factors in inequality[side]]
        for side in ("lhs", "rhs")
    }
