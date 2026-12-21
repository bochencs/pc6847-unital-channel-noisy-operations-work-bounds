"""Check all nonempty qutrit Weyl supports and several exact constants.

The support checks use integer arithmetic. No external packages are required.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def integer_rank(rows):
    # Integer Gaussian elimination. A product of unit pivots witnesses a
    # full-rank minor of determinant 1 or -1 in the original system.
    matrix = [list(row) for row in rows]
    rank = 0
    unit_pivots = True
    if not matrix:
        return rank, unit_pivots
    for column in range(len(matrix[0])):
        choices = [i for i in range(rank, len(matrix)) if matrix[i][column]]
        if not choices:
            continue
        pivot = min(choices, key=lambda i: abs(matrix[i][column]))
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        row = matrix[rank]
        unit_pivots &= abs(row[column]) == 1
        for i in range(rank + 1, len(matrix)):
            other = matrix[i]
            if other[column]:
                matrix[i] = [x * row[column] - y * other[column] for x, y in zip(other, row)]
        rank += 1
    return rank, unit_pivots


def check_supports():
    plane = tuple(product(range(3), repeat=2))
    directions = []
    for a, b in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        directions.append([
            frozenset((x, y) for x, y in plane if (a * x + b * y) % 3 == c)
            for c in range(3)
        ])
    counts = Counter()
    for size in range(1, 10):
        for points in combinations(plane, size):
            support = set(points)
            marked = [row for row in directions if any(not support & line for line in row)]
            constraints = [[1] * size]
            for row in marked:
                constraints += [[int(x in line) for x in points] for line in row]
            rank, unit_minor = integer_rank(constraints)
            assert unit_minor
            variations = []
            for row in directions:
                for line in row:
                    if line <= support:
                        for i, j in combinations(sorted(line), 2):
                            variations.append([int(x == i) - int(x == j) for x in points])
            # Opposite corners of a parallelogram have the same midpoint.
            for a, b in combinations(points, 2):
                for c, d in combinations(points, 2):
                    if a >= c or len({a, b, c, d}) != 4:
                        continue
                    if all((a[i] + b[i] - c[i] - d[i]) % 3 == 0 for i in range(2)):
                        variations.append([int(x in (a, b)) - int(x in (c, d)) for x in points])
            assert all(sum(x * y for x, y in zip(row, v)) == 0
                       for v in variations for row in constraints)
            dimension, _ = integer_rank(variations)
            assert rank + dimension == size
            counts[size, len(marked), dimension] += 1
    print("support size | marked directions | variation dimension | supports")
    for key in sorted(counts):
        print(*key, counts[key])
    assert sum(counts.values()) == 511


def check_constants():
    # For b*a >= 512, replace 3*sqrt(2) by the larger 17/4.
    relative = Fraction(17, 4 * 512)
    assert 2 * relative + relative**2 + Fraction(84 * 9, 512**2) < Fraction(1, 50)
    assert Fraction(50, 49) < (1 + Fraction(2, 192)) ** 2
    assert Fraction(50, 51) > (1 - Fraction(2, 192)) ** 2
    assert Fraction(1, 2) - Fraction(84, 192) == Fraction(1, 16)
    for bath in range(3, 301, 3):
        t = Fraction(1, 8 * bath)
        x = t / (4 - 2 * t)
        # The one-slot distribution has smaller fidelity than the zero-slot law.
        # Equivalently t is below (1-sqrt(1-1/b))/2.
        assert (1 - 2 * t) ** 2 > 1 - Fraction(1, bath)
        assert 0 < x < Fraction(4, 9)
        assert 1 - 2 * x == (1 - t) / (1 - t / 2)
        assert x == t / (4 * (1 - t / 2))
    print("Large-bath error constants and 100 small-weight leakage examples passed")


if __name__ == "__main__":
    check_supports()
    check_constants()
