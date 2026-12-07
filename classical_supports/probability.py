"""Exact evaluation of certificates on observed probability distributions."""

from fractions import Fraction
from functools import cache
from itertools import product
from math import prod
import re
import sys
from unicodedata import decimal


def rational(value):
    """Parse a rational without silently rounding a binary float."""
    if type(value) not in (int, str, Fraction):
        raise ValueError("probabilities must be integers, rational strings, or Fraction objects")
    if type(value) is str and ("e" in value.lower()):
        # Fraction expands scientific notation to an integer power of ten.
        # Apply the interpreter's decimal conversion limit before expansion.
        exponent = re.search(r"[eE]([+-]?[\d_]+)\s*$", value)
        if exponent:
            # Keep the default guard when a process opts out of Python's cap.
            # Compare decimal digits before parsing an arbitrarily long exponent.
            limit = str(sys.get_int_max_str_digits() or sys.int_info.default_max_str_digits)
            digits = exponent.group(1).lstrip("+-").replace("_", "")
            if not digits.isascii():
                digits = "".join(str(decimal(ch)) for ch in digits)
            magnitude = digits.lstrip("0") or "0"
            if (len(magnitude), magnitude) > (len(limit), limit):
                raise ValueError("decimal exponent exceeds the rational parser's digit limit")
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


def term_evaluator(case, masses):
    """Price immutable marginal products under one exact observed distribution."""
    probabilities = distribution(case, masses)
    outcomes = product(*(range(card) for card in case.cards))
    positive = tuple((event, p) for event, p in zip(outcomes, probabilities) if p)

    @cache
    def marginal(factor):
        return sum((p for event, p in positive if all(event[v] == a for v, a in factor)),
                   Fraction())

    @cache
    def price(term):
        return prod((marginal(factor) for factor in term), start=Fraction(1))
    return price


def evaluate_inequality(case, inequality, target):
    """Return lhs, rhs and lhs minus rhs for a verified observable inequality."""
    price = term_evaluator(case, target)

    def side(terms):
        return sum((rational(c) * price(tuple(tuple(map(tuple, f)) for f in factors))
                    for c, factors in terms), Fraction())

    lhs = side(inequality["lhs"])
    rhs = side(inequality["rhs"])
    return lhs, rhs, lhs - rhs


def named_inequality(case, inequality):
    """Name each variable and preserve the integer outcome in every factor."""
    return {
        side: [{"coefficient": c, "factors": [
            {case.variables[v]: a for v, a in factor}
            for factor in factors
        ]} for c, factors in inequality[side]]
        for side in ("lhs", "rhs")
    }
