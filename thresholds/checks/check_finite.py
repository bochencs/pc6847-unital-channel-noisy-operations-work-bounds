"""Check the two dimension conversions and finite extraction in Section 6."""
from fractions import Fraction
from itertools import product
from math import gcd

import numpy as np


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=4e-12, atol=4e-12)


def check_probabilities():
    count = 0
    for numerator in range(2, 82):
        for denominator in range(1, numerator):
            if gcd(numerator, denominator) != 1:
                continue
            ratio = Fraction(numerator, denominator)
            for bits in range(7):
                budget = 2**bits
                if budget >= ratio:
                    break
                p0 = (ratio/budget-1)/(ratio-1)
                p1 = ratio/(budget*(ratio-1))
                assert p0 > 0 and p1 > 0
                assert p0+(budget-1)*p1 == 1
                assert (1+(ratio-1)*p0)/ratio == Fraction(1, budget)
                assert (ratio-1)*p1/ratio == Fraction(1, budget)
                assert ratio*(denominator*3) == numerator*3
                count += 1
    return count


def unitary(size, rng):
    return np.linalg.qr(
        rng.normal(size=(size, size))+1j*rng.normal(size=(size, size))
    )[0]


def reduced_choi(left, right, d):
    # Rows and columns list environment coordinates before system coordinates.
    rows, cols = left.shape
    x = left.reshape(rows//d, d, cols//d, d)
    y = right.reshape(rows//d, d, cols//d, d)
    return np.einsum("aibj,akbl->ijkl", x, y.conj()) / cols


def check_extraction(p, q, copies, ancillary, d, rng):
    # The second system has a zero-work channel given by R. Mix both baths
    # independently to test that its Choi recovery is basis independent.
    e, b = p*copies, q*copies
    n = b*ancillary*d
    r = unitary(ancillary*d, rng)
    target = reduced_choi(r, r, d)
    left = np.kron(unitary(e*ancillary, rng), np.eye(d))
    right = np.kron(unitary(b*ancillary, rng), np.eye(d))
    blocks = np.empty((e, b, e*ancillary*d, n), dtype=complex)
    for row, col in product(range(e), range(b)):
        indicator = np.zeros((e, b))
        indicator[row, col] = 1
        blocks[row, col] = left @ np.kron(indicator, r) @ right
    # (F4) on matrix units after polarization.
    for _ in range(18):
        a, c = rng.integers(e, size=2)
        i, j = rng.integers(b, size=2)
        for row, col in [(a, i), (a, j), (c, i), (c, j)]:
            cross = reduced_choi(blocks[a, i], blocks[row, col], d)
            close(cross, int(a == row and i == col)*target/b)
    # Control phases recover every matrix unit, including non-first columns.
    recovered = np.empty_like(blocks)
    for a, i in product(range(e), range(b)):
        rows = rng.permutation([x for x in range(e) if x != a])[:b-1]
        rows = np.insert(rows, i, a)
        injection = np.eye(e)[:, rows]
        plus = left @ np.kron(injection, r) @ right
        injection[:, i] *= -1
        minus = left @ np.kron(injection, r) @ right
        recovered[a, i] = (plus-minus)/2
    close(recovered, blocks)

    # (F7) and the final mixed bath. Different bijections reuse t indices
    # within each column. Tracing out both new registers must recover R.
    for _ in range(5):
        jmat = np.zeros((p*n, p*n), dtype=complex)
        permutation = rng.permutation(q*e).reshape(p, b)
        width = e*ancillary*d
        for col, i in product(range(p), range(b)):
            t, row = divmod(permutation[col, i], e)
            jmat[t*width:(t+1)*width, col*n:(col+1)*n] += recovered[row, i]
        close(jmat.conj().T @ jmat, np.eye(p*n))
        close(reduced_choi(jmat, jmat, d), target)


if __name__ == "__main__":
    count = check_probabilities()
    print("Exact rational filler and dimension identities", count)
    rng = np.random.default_rng(684706)
    examples = [(2, 1), (3, 2), (4, 3), (5, 2), (5, 3), (7, 2)]
    for p, q in examples:
        for copies, ancillary, d in [(1, 2, 2), (2, 1, 3), (2, 2, 2)]:
            check_extraction(p, q, copies, ancillary, d, rng)
    print("Polarized Gram, finite controls and extraction passed for",
          len(examples)*3, "sizes and", len(examples)*15, "bijections")

