"""Exact arithmetic for finite fractional cover optimization."""

from fractions import Fraction
from math import lcm

from .._rational_linear import solve_equalities
from ..decision import _Limit, _tick


def score_vector(weights, widths, root_width):
    """Clear denominators without giving the native solver any rounded weights."""
    charges = tuple(weight / width for weight, width in zip(weights, widths, strict=True))
    unit = root_width
    for charge in charges:
        unit = lcm(unit, charge.denominator)
        if unit.bit_length() > 4096:
            raise _Limit("fractional score denominator limit")
    return tuple(int(unit * charge) for charge in charges), unit // root_width


def covers_profiles(profiles, weights, widths, root_width, deadline):
    coefficients, demand = score_vector(weights, widths, root_width)
    active = tuple((j, value) for j, value in enumerate(coefficients) if value)
    for _, counts, needed in profiles:
        _tick(deadline)
        if sum(counts[j] * value for j, value in active) < needed * demand:
            return False
    return True


def primal(result, profiles, costs, widths, root_width, deadline):
    """Prefer exact tight equations and check every retained table."""
    active = tuple(j for j, weight in enumerate(result.x) if weight > 1e-10)
    tight = sorted(range(len(profiles)), key=lambda i: abs(result.ineqlin.residual[i]))

    def equations():
        for i in tight:
            if abs(result.ineqlin.residual[i]) > 1e-7:
                break
            _, counts, needed = profiles[i]
            yield tuple(Fraction(counts[j], widths[j]) for j in active), Fraction(needed, root_width)

    options = []
    if active:
        solution = solve_equalities(equations(), len(active), check=lambda: _tick(deadline))
        if solution is not None:
            sparse = dict(zip(active, solution, strict=True))
            options.append(tuple(sparse.get(j, Fraction(0)) for j in range(len(costs))))
    rounded = tuple(Fraction(float(value)).limit_denominator(1_000_000) for value in result.x)
    options.append(rounded)
    checked = []
    for weights in options:
        if any(weight < 0 for weight in weights):
            continue
        # A row with one hit at weight equal to its width already meets
        # the maximum possible demand, so larger individual weights are redundant.
        bounded = tuple(min(weight, Fraction(width)) for weight, width in zip(weights, widths, strict=True))
        if covers_profiles(profiles, bounded, widths, root_width, deadline):
            checked.append(bounded)
    if not checked:
        return None
    return min(checked, key=lambda weights: sum(w * cost for w, cost in zip(weights, costs, strict=True)))


def dual_bound(profiles, prices, costs, widths, root_width, deadline):
    """Verify a nonnegative dual against every candidate column in the pool."""
    if len(prices) != len(profiles) or any(price < 0 for price in prices):
        return None
    used = [(counts, needed, price) for (_, counts, needed), price in zip(profiles, prices, strict=True) if price]
    for j, (cost, width) in enumerate(zip(costs, widths, strict=True)):
        _tick(deadline)
        if sum(price * counts[j] for counts, _, price in used) > cost * width:
            return None
    return sum((price * needed for _, needed, price in used), Fraction(0)) / root_width


def dual(result, profiles, weights, costs, widths, root_width, deadline):
    """Recover prices giving a bound exactly equal to the verified primal cost."""
    target = sum((w * c for w, c in zip(weights, costs, strict=True)), Fraction(0))
    if target == 0:
        return []  # Nonnegativity already proves optimality.
    marginal = -result.ineqlin.marginals
    active = tuple(i for i, value in enumerate(marginal) if value > 1e-11)
    if not active:
        return None
    ordered = sorted(range(len(costs)), key=lambda j: (weights[j] == 0, abs(result.lower.marginals[j])))

    def equations():
        for j in ordered:
            if weights[j] == 0 and abs(result.lower.marginals[j]) > 1e-7:
                break
            yield tuple(Fraction(profiles[i][1][j], widths[j]) for i in active), costs[j]

    rational = tuple(Fraction(float(value)).limit_denominator(1_000_000) for value in marginal)
    options = [rational]
    solution = solve_equalities(equations(), len(active), check=lambda: _tick(deadline))
    if solution is not None:
        sparse = dict(zip(active, solution, strict=True))
        options.insert(0, tuple(sparse.get(i, Fraction(0)) for i in range(len(profiles))))
    for prices in options:
        if dual_bound(profiles, prices, costs, widths, root_width, deadline) == target:
            try:
                encoded = sorted((list(cell), str(price))
                                 for (cell, _, _), price in zip(profiles, prices, strict=True) if price)
            except ValueError:
                continue
            if all(len(value) <= 4096 for _, value in encoded):
                return encoded
    return None
