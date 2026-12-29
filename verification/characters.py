#!/usr/bin/env python3
"""Compute four exact character ranks for the quadratic constant-field ODE.

Vertices are numbered 0 through 7. A directed variable h_ij has character
e_i-e_j. Multiplication is commutative after complexifying the oriented
entries. The derivation below omits the common nonzero factor i.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement


WIDTHS = (1, 1, 2, 2, 4, 4, 8, 8)
EDGES = tuple((i, j) for i in range(len(WIDTHS)) for j in range(len(WIDTHS))
              if WIDTHS[i] != WIDTHS[j])


def character(monomial):
    weight = [0] * len(WIDTHS)
    for i, j in monomial:
        weight[i] += 1
        weight[j] -= 1
    return tuple(weight)


def derivative(monomial):
    """Split each edge in turn through every admissible intermediate vertex."""
    result = Counter()
    for position, (i, j) in enumerate(monomial):
        remaining = monomial[:position] + monomial[position + 1:]
        for k, width in enumerate(WIDTHS):
            if width != WIDTHS[i] and width != WIDTHS[j]:
                target = tuple(sorted(remaining + ((i, k), (k, j))))
                result[target] += WIDTHS[i] - WIDTHS[j]
    return {target: value for target, value in result.items() if value}


def rational_rank(columns, targets):
    matrix = [[Fraction(col.get(target, 0)) for col in columns] for target in targets]
    rank = 0
    for j in range(len(columns)):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        pivot_row = matrix[rank]
        for i in range(rank + 1, len(matrix)):
            row = matrix[i]
            if row[j]:
                scale = row[j] / pivot_row[j]
                for k in range(j, len(row)):
                    row[k] -= scale * pivot_row[k]
        rank += 1
    return rank


def main():
    # Each representative specifies the desired weight; it need not itself be
    # a monomial of allowed edges. The character e_0-e_1 is an example.
    cases = [
        ("disconnected quadratic", 2, ((0, 2), (4, 6)), (2, 12, 2), 12),
        ("distinct-width quadratic", 2, ((0, 2),), (4, 24, 4), 41),
        ("same-width quadratic", 2, ((0, 1),), (6, 24, 5), 24),
        ("same-width cubic", 3, ((0, 1),), (24, 144, 24), 216),
    ]
    print("Case | domain | target rows occurring | rank | full target dimension")
    for name, degree, representative, expected, expected_full in cases:
        weight = character(representative)
        domain = [m for m in combinations_with_replacement(EDGES, degree)
                  if character(m) == weight]
        columns = [derivative(m) for m in domain]
        targets = sorted(set().union(*columns))
        assert all(character(m) == weight for m in targets)
        result = len(domain), len(targets), rational_rank(columns, targets)
        full = sum(character(m) == weight
                   for m in combinations_with_replacement(EDGES, degree + 1))
        assert result == expected and full == expected_full, (name, result, full)

        if name == "same-width quadratic":
            # The surviving matrix charge has path coefficient 1/(a_0-a_k).
            coefficients = []
            for path in domain:
                middle = next(k for i, k in path if i == 0)
                coefficients.append(Fraction(1, WIDTHS[0] - WIDTHS[middle]))
            assert all(sum(c * col.get(m, 0) for c, col in zip(coefficients, columns)) == 0
                       for m in targets)
        print(name, *result, full, sep=" | ")


if __name__ == "__main__":
    main()
