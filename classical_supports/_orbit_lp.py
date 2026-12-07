"""Numerical discovery with exact reconstruction of primal and dual vectors."""
from __future__ import annotations

from fractions import Fraction
from time import monotonic

from ._orbit_tables import OrbitLimit, check_time


def _solve_equalities(equations, size, deadline, *, full_rank=True):
    """Solve by rational elimination, with free corrections set to zero."""
    basis = {}
    for coefficients, rhs in equations:
        check_time(deadline)
        row = [Fraction(value) for value in (*coefficients, rhs)]
        for j in sorted(basis):
            if row[j]:
                scale = row[j]
                row = [a - scale * b for a, b in zip(row, basis[j], strict=True)]
        pivot = next((j for j in range(size) if row[j]), None)
        if pivot is not None:
            basis[pivot] = [value / row[pivot] for value in row]
        elif row[-1]:
            return None
        if len(basis) == size:
            break
    if full_rank and len(basis) != size:
        return None
    answer = [Fraction(0)] * size
    for j in sorted(basis, reverse=True):
        check_time(deadline)
        row = basis[j]
        answer[j] = row[-1] - sum(row[i] * answer[i] for i in range(j + 1, size))
    return tuple(answer)


def _options(deadline):
    if deadline is None:
        return {}
    remaining = deadline - monotonic()
    if remaining <= 0:
        raise OrbitLimit("time limit")
    return {"time_limit": remaining}


def _matching_table_prices(rows, sizes, deadline):
    """Recover a zero dual from a strictly positive numerical orbit distribution."""
    import numpy as np
    from scipy.optimize import linprog

    count = len(sizes)
    coefficients = [row.counts for row in rows] + [tuple(sizes)]
    goals = [row.cost for row in rows] + [Fraction(1)]
    matrix = np.asarray(coefficients, dtype=np.float64)
    # Every orbit weight per table is written as a nonnegative residual plus
    # a shared floor. Maximizing the floor leaves room for exact corrections.
    result = linprog([0] * count + [-1], A_eq=np.column_stack((matrix, matrix.sum(axis=1))),
                     b_eq=[float(goal) for goal in goals], bounds=(0, None), method="highs",
                     options=_options(deadline))
    if not result.success or result.x[-1] <= 0:
        return None
    estimate = tuple(Fraction(float(x + result.x[-1])).limit_denominator(10**9) for x in result.x[:-1])
    equations = (
        (row, goal - sum(a * x for a, x in zip(row, estimate, strict=True)))
        for row, goal in zip(coefficients, goals, strict=True)
    )
    correction = _solve_equalities(equations, count, deadline, full_rank=False)
    if correction is None:
        return None
    answer = tuple(x + dx for x, dx in zip(estimate, correction, strict=True))
    if any(x < 0 for x in answer):
        return None
    for row, goal in zip(coefficients, goals, strict=True):
        check_time(deadline)
        if sum(a * x for a, x in zip(row, answer, strict=True)) != goal:
            return None
    return Fraction(0), tuple((i, weight) for i, weight in enumerate(answer) if weight)


def exact_optimum(rows, sizes, deadline):
    """Return an exact feasible primal, and an exact dual when recovered."""
    import numpy as np
    from scipy.optimize import linprog

    orbit_count = len(sizes)
    if not rows:
        return (), (Fraction(0), ())
    matrix = np.empty((orbit_count + 1, len(rows)), dtype=np.float64)
    for j, row in enumerate(rows):
        check_time(deadline)
        matrix[:-1, j] = row.counts
    matrix[-1, :] = 1
    rhs = np.zeros(orbit_count + 1)
    rhs[-1] = 1
    result = linprog(
        [-float(row.cost) for row in rows], A_ub=matrix, b_ub=rhs,
        bounds=(0, None), method="highs", options=_options(deadline),
    )
    if not result.success:
        raise OrbitLimit(f"linear search finished with status {result.status}")

    def valid_primal(primal):
        if any(weight < 0 for _, weight in primal) or sum(weight for _, weight in primal) > 1:
            return False
        for i in range(orbit_count):
            check_time(deadline)
            if sum(rows[j].counts[i] * weight for j, weight in primal) > 0:
                return False
        return True

    active = tuple(j for j, x in enumerate(result.x) if x > 1e-10)
    primal = tuple((j, Fraction(float(result.x[j])).limit_denominator(1_000_000)) for j in active)
    if not valid_primal(primal):
        tight = sorted(range(orbit_count + 1), key=lambda i: abs(result.ineqlin.residual[i]))
        equations = (
            (tuple(rows[j].counts[i] if i < orbit_count else 1 for j in active), int(i == orbit_count))
            for i in tight
        )
        solution = _solve_equalities(equations, len(active), deadline)
        if solution is None:
            raise OrbitLimit("could not reconstruct an exact feasible primal")
        primal = tuple(zip(active, solution, strict=True))
        if not valid_primal(primal):
            raise OrbitLimit("could not reconstruct an exact feasible primal")

    gap = sum((rows[j].cost * weight for j, weight in primal), Fraction(0))
    marginal = result.ineqlin.marginals
    prices = tuple(i for i, y in enumerate(marginal) if y < -1e-11)

    def dual_coefficient(row, i):
        return row.counts[i] if i < orbit_count else 1

    tight_columns = sorted(range(len(rows)), key=lambda j: abs(result.lower.marginals[j]))
    ordered = (*active, *(j for j in tight_columns if j not in active))
    equations = (
        (tuple(dual_coefficient(rows[j], i) for i in prices), rows[j].cost)
        for j in ordered
    )
    solution = _solve_equalities(equations, len(prices), deadline)
    if solution is not None and all(y >= 0 for y in solution):
        price_map = dict(zip(prices, solution, strict=True))
        budget_price = price_map.pop(orbit_count, Fraction(0))
        dual = tuple((i, price_map[i]) for i in prices if i in price_map and price_map[i])
        if budget_price == gap:
            for row in rows:
                check_time(deadline)
                if budget_price + sum(row.counts[i] * y for i, y in dual) < row.cost:
                    break
            else:
                return primal, (budget_price, dual)
    return primal, _matching_table_prices(rows, sizes, deadline) if gap == 0 else None
