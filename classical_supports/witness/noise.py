"""Exact first loss of strict violation along a white-noise mixture.

The parameter t is the fraction of global uniform noise added to the uniform
distribution on the given support. Polynomials use ascending powers of t.
"""
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm, prod

from ..probability import rational


def _trim(coefficients):
    while coefficients and not coefficients[-1]:
        coefficients.pop()
    return tuple(coefficients)


def _noise_polynomial(case, inequality):
    """Substitute each cylinder probability as an affine function of t."""
    marginals = {}

    def affine(pattern):
        assignments = {}
        for v, y in pattern:
            if (type(v) is not int or not 0 <= v < len(case.cards)
                    or type(y) is not int or not 0 <= y < case.cards[v]):
                raise ValueError("cylinder outside the declared outcomes")
            if v in assignments and assignments[v] != y:
                return Fraction(0), Fraction(0)
            assignments[v] = y
        key = tuple(sorted(assignments.items()))
        if key not in marginals:
            matches = sum(all(e[v] == y for v, y in key) for e in case.events)
            start = Fraction(matches, len(case.events))
            end = Fraction(1, prod(case.cards[v] for v in assignments))
            marginals[key] = start, end - start
        return marginals[key]

    total = []
    for side, sign in (("lhs", 1), ("rhs", -1)):
        for coefficient, factors in inequality[side]:
            term = [sign * rational(coefficient)]
            for factor in factors:
                start, slope = affine(factor)
                if not start and not slope:
                    term = []
                    break
                if not slope:
                    term = [c * start for c in term]
                    continue
                expanded = [Fraction(0)] * (len(term) + 1)
                for i, c in enumerate(term):
                    expanded[i] += c * start
                    expanded[i + 1] += c * slope
                term = expanded
            total.extend([Fraction(0)] * (len(term) - len(total)))
            for i, c in enumerate(term):
                total[i] += c
    return _trim(total)


def _primitive(poly):
    """A positive rescaling to relatively prime integer coefficients."""
    denominator = lcm(*(Fraction(c).denominator for c in poly))
    integers = [int(c * denominator) for c in poly]
    divisor = gcd(*integers)
    return tuple(c // divisor for c in integers) if divisor else ()


def _divide(a, b):
    rest = list(a)
    quotient = [0] * max(0, len(a) - len(b) + 1)
    while len(rest) >= len(b):
        shift = len(rest) - len(b)
        factor = Fraction(rest[-1], b[-1])
        quotient[shift] = factor
        for i, c in enumerate(b):
            rest[shift + i] -= factor * c
        while rest and not rest[-1]:
            rest.pop()
    return _trim(quotient), tuple(rest)


def _gcd(a, b):
    while b:
        a, b = b, _primitive(_divide(a, b)[1])
    return a


def _derivative(poly):
    return tuple(i * poly[i] for i in range(1, len(poly)))


@lru_cache(maxsize=128)
def _sturm(poly):
    # Square-free reduction makes a tangent contact one distinct root.
    a = _primitive(poly)
    if len(a) < 2:
        return (a,)
    square_free, _ = _divide(a, _gcd(a, _derivative(a)))
    a = _primitive(square_free)
    chain = [a, _primitive(_derivative(a))]
    while chain[-1]:
        rest = _divide(chain[-2], chain[-1])[1]
        if not rest:
            break
        chain.append(_primitive([-c for c in rest]))
    return tuple(chain)


def _sign(poly, x):
    """Horner evaluation times the positive denominator to the degree."""
    if not poly:
        return 0
    value, scale = poly[-1], 1
    for c in reversed(poly[:-1]):
        scale *= x.denominator
        value = value * x.numerator + c * scale
    return (value > 0) - (value < 0)


def _variations(chain, x):
    previous = 0
    changes = 0
    for poly in chain:
        current = _sign(poly, x)
        if current:
            changes += bool(previous and current != previous)
            previous = current
    return changes


@lru_cache(maxsize=256)
def _first(chain, width):
    """Isolate the first distinct root in (0,1], or report its absence."""
    lo, hi = Fraction(0), Fraction(1)
    initial = _variations(chain, lo)
    count = initial - _variations(chain, hi)
    if not count:
        return None
    while True:
        if count == 1:
            if _sign(chain[0], hi) == 0:
                return hi, hi
            if hi - lo <= width:
                return lo, hi
        mid = (lo + hi) / 2
        left_count = initial - _variations(chain, mid)
        if left_count:
            hi, count = mid, left_count
        else:
            lo = mid


def noise_crossing(case, inequality, *, bits=48):
    """Return the exact margin polynomial and the first loss of strict violation.

    A non-point interval contains exactly one distinct root, in (lo, hi],
    and has width at most 2**-bits. A tangent zero ends the initial interval
    of strict violation even if the inequality is violated again afterwards.
    The caller can separately check the inequality's causal certificate.
    """
    if type(bits) is not int or bits < 0:
        raise ValueError("bits must be a nonnegative integer")
    poly = _noise_polynomial(case, inequality)
    if not poly or poly[0] <= 0:
        status, interval = "not-violated-at-zero", (0, 0)
    else:
        interval = _first(_sturm(poly), Fraction(1, 1 << bits))
        status = "positive-through-one" if interval is None else "first-loss"
    return {"polynomial": [str(c) for c in poly] or ["0"], "bits": bits, "status": status,
            "interval": None if interval is None else [str(c) for c in interval]}


def verify_noise_crossing(case, inequality, report, *, max_bits=1024):
    """Rebuild the polynomial and replay the isolation using exact arithmetic."""
    if not isinstance(report, dict) or type(report.get("bits")) is not int:
        return False
    bits = report["bits"]
    if bits < 0 or (max_bits is not None and bits > max_bits):
        return False
    try:
        return report == noise_crossing(case, inequality, bits=bits)
    except (KeyError, TypeError, ValueError, ArithmeticError):
        return False


def compare_crossings(left, right):
    """Order two reports by first loss, returning -1, 0 or 1.

    A larger value means greater tolerance. A margin positive through t=1
    ranks after every actual loss. Only the two margin polynomials are used.
    """
    polys = [_trim([rational(c) for c in report["polynomial"]]) for report in (left, right)]
    if polys[0] == polys[1]:
        return 0
    starts = [bool(poly and poly[0] > 0) for poly in polys]
    if not all(starts):
        return int(starts[0]) - int(starts[1])
    chains = [_sturm(poly) for poly in polys]
    width = Fraction(1, 1 << 24)
    a, b = (_first(chain, width) for chain in chains)
    if a is None or b is None:
        return int(a is None) - int(b is None)
    common = None
    while True:
        if a[1] < b[0]:
            return -1
        if b[1] < a[0]:
            return 1
        if common is None:
            common = _sturm(_gcd(chains[0][0], chains[1][0]))
        lo, hi = max(a[0], b[0]), min(a[1], b[1])
        # In either closed isolating interval the sole possible common
        # zero is its first root (the left endpoint is root-free unless a point).
        if _sign(common[0], lo) == 0 or _variations(common, lo) > _variations(common, hi):
            return 0
        width *= width
        a, b = (_first(chain, width) for chain in chains)
