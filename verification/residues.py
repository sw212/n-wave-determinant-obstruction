#!/usr/bin/env python3
"""Verify the four five-cycle residue and determinant coefficients exactly."""

from fractions import Fraction
from math import prod


WIDTHS = (1, 2, 4, 8)
PHYSICAL_WIDTHS = tuple(width for width in WIDTHS for _ in range(2))


def five_cycle(repeated_width):
    """Choose the two distinct copies of the repeated width nonadjacently."""
    i = PHYSICAL_WIDTHS.index(repeated_width)
    j, k, l = (PHYSICAL_WIDTHS.index(w) for w in WIDTHS if w != repeated_width)
    return i, j, i + 1, k, l


def negative_residue(cycle, pole):
    """Return minus the residue of the reciprocal of the cycle's five factors."""
    factors = [pole - PHYSICAL_WIDTHS[i] for i in cycle]
    nonzero = [factor for factor in factors if factor]
    order = len(factors) - len(nonzero)
    regular_value = Fraction(1, prod(nonzero))
    if order == 1:
        return -regular_value
    if order == 2:
        # Minus the derivative of the regular reciprocal product at the pole.
        return regular_value * sum(Fraction(1, factor) for factor in nonzero)
    raise ValueError(f"expected a simple or double pole, got order {order}")


def determinant_coefficient(cycle):
    """Evaluate the unique Leibniz term containing every directed cycle edge."""
    permutation = list(range(len(PHYSICAL_WIDTHS)))
    for i, j in zip(cycle, cycle[1:] + cycle[:1]):
        permutation[i] = j
    inversions = sum(a > b for i, a in enumerate(permutation)
                     for b in permutation[i + 1:])
    diagonal = prod(w for i, w in enumerate(PHYSICAL_WIDTHS) if i not in cycle)
    # Each selected off-diagonal entry of A-H contributes another minus sign.
    return (-1) ** (inversions + len(cycle)) * diagonal


def main():
    cycles = [five_cycle(width) for width in WIDTHS]
    table = [[negative_residue(cycle, pole) for cycle in cycles] for pole in WIDTHS]
    expected = [
        ["31/441", "-1/21", "-1/63", "-1/147"],
        ["-1/12", "1/36", "1/24", "1/72"],
        ["1/72", "1/48", "-7/288", "-1/96"],
        ["-1/1176", "-1/1008", "-1/672", "47/14112"],
    ]
    assert table == [[Fraction(entry) for entry in row] for row in expected]
    assert all(sum(row) == 0 for row in table)
    coefficients = [determinant_coefficient(cycle) for cycle in cycles]
    assert coefficients == [-64, -32, -16, -8] and sum(coefficients) == -120

    print("Charge width | coefficients by repeated width (1, 2, 4, 8) | sum")
    for width, row in zip(WIDTHS, table):
        print(width, "|", " ".join(map(str, row)), "|", sum(row))
    print("Determinant |", " ".join(map(str, coefficients)), "|", sum(coefficients))


if __name__ == "__main__":
    main()
