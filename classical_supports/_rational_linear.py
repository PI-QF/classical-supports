"""Rational elimination for exact witness optimization receipts."""

from fractions import Fraction


def solve_equalities(equations, size, *, check, full_rank=True):
    """Solve by rational elimination, with free corrections set to zero."""
    basis = {}
    for coefficients, rhs in equations:
        check()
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
        check()
        row = basis[j]
        answer[j] = row[-1] - sum(row[i] * answer[i] for i in range(j + 1, size))
    return tuple(answer)
