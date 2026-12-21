"""Local algebra checks for Appendix B. Uses only Python and NumPy."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import isqrt

import numpy as np


def relative(pi, sigma):
    return tuple(pi.index(i) for i in sigma)


def cycle_sizes(pi):
    used = set()
    lengths = []
    for i in range(len(pi)):
        if i not in used:
            length = 0
            while i not in used:
                used.add(i)
                length += 1
                i = pi[i]
            lengths.append(length)
    return lengths


def matching(pi):
    pair = [0]*(2*len(pi))
    for ordinary, adjoint in enumerate(pi):
        pair[2*ordinary+1] = 2*adjoint
        pair[2*adjoint] = 2*ordinary+1
    return pair


def check_pairings(order):
    group = list(permutations(range(order)))
    rank = {pi: order-len(cycle_sizes(pi)) for pi in group}
    full = tuple(range(1, order))+(0,)
    pair = {pi: matching(pi) for pi in group}
    moments = Counter()
    ordered = 0
    for pi in group:
        for sigma in group:
            rel = relative(pi, sigma)
            d = rank[rel]
            # Count one power of sqrt(b) only for a simultaneous opening
            # and closure. Reverse the whole traversal to test the cut used
            # in the residual estimate.
            row, col = pair[pi], pair[sigma]
            for start in range(2*order):
                mixed = 0
                for i, (r, c) in enumerate(zip(row, col)):
                    pos = (i-start) % (2*order)
                    mixed += ((r-start) % (2*order) < pos) != ((c-start) % (2*order) < pos)
                assert mixed <= 2*d
            if rank[pi]+d+rank[relative(sigma, full)] != order-1:
                continue
            ordered += 1
            # Walk paired edges in the order used by the cyclic products.
            walk = tuple(row[i] if i % 2 == 0 else col[i] for i in range(2*order))
            blocks = []
            for i in range(2*order):
                if any(i in block for block in blocks):
                    continue
                current = i
                block = []
                while current not in block:
                    block.append(current)
                    current = walk[current]
                assert current == i and block == sorted(block)
                blocks.append(block)
            assert sum(block[0] % 2 for block in blocks) == rank[pi]
            assert sorted(len(block)//2 for block in blocks) == sorted(cycle_sizes(rel))
            for block in blocks:
                for other in blocks:
                    if block != other:
                        gaps = {sum(x < y for x in block) % len(block) for y in other}
                        assert len(gaps) == 1
            if max(cycle_sizes(rel)) <= 2:
                moments[rank[pi], d] += 1
    return len(group)**2, ordered, moments


def formal_moments(order):
    # Coefficients of h^i (-delta)^j in M=1+zMN-delta*z^2*M^2*N^2.
    m = [Counter({(0, 0): 1})]
    n = [Counter({(0, 0): 1})]
    linear = []

    def add_product(result, left, right, power=0):
        for (i, j), q in left.items():
            for (a, b), p in right.items():
                result[i+a, j+b+power] += p*q

    for degree in range(1, order+1):
        term = Counter()
        for k in range(degree):
            add_product(term, m[k], n[degree-1-k])
        linear.append(term)
        value = term.copy()
        for k in range(degree-1):
            add_product(value, linear[k], linear[degree-2-k], 1)
        m.append(value)
        n.append(Counter({(i+1, j): q for (i, j), q in value.items()}))
    return m


def four_squares(value):
    pairs = {}
    for i in range(isqrt(value)+1):
        for j in range(isqrt(value-i*i)+1):
            pairs[i*i+j*j] = (i, j)
    for a, pair in pairs.items():
        if value-a in pairs:
            return pair+pairs[value-a]
    raise AssertionError(value)


def quaternion_matrix(norm, left):
    a, b, c, d = four_squares(norm.numerator*norm.denominator)
    sign = 1 if left else -1
    return np.array([
        [a, -b, -c, -d], [b, a, -sign*d, sign*c],
        [c, sign*d, a, -sign*b], [d, -sign*c, sign*b, a],
    ], dtype=object) * Fraction(1, norm.denominator)


def check_quaternion(z):
    a, b = quaternion_matrix(1-z/4, True), quaternion_matrix(z/4, False)
    matrix = np.block([[a, -b.T], [b, a.T]])
    np.testing.assert_array_equal(matrix.T @ matrix, np.eye(8, dtype=int))
    # On the first class the old projection has four coordinates, all
    # carrying v. The new transfer to the u sector is z.
    proj = matrix[:, :4] @ matrix[:, :4].T
    assert np.trace(proj[4:, 4:]) == z
    assert np.trace(proj[:4, :4]) == 4-z


def check_inverse():
    for h in [Fraction(1, 2), Fraction(14, 15), Fraction(5, 32)]:
        for s in [0, Fraction(1, 7), 1, 3, 13]:
            det = [Fraction(1), 1+h+s]
            for _ in range(19):
                det.append((1+h+s)*det[-1]-h*det[-2])
            for r in range(1, 20):
                den = (-1)**r * (det[r]-h*det[r-1])
                coeff = [(-1)**(j+r)*det[r-1-j]/den for j in range(r)]
                residual = [Fraction(1)]+[Fraction(0)]*r
                for j, a in enumerate(coeff):
                    assert abs(a) <= 1/((1+s-h)*(1+s)**j)
                    residual[j] -= (1+s+(h if j else 0))*a
                    residual[j+1] -= a
                    if j:
                        residual[j-1] -= h*a
                assert residual[:-1] == [0]*r
                assert residual[-1] == 1/den


def clip(matrix, limit):
    values, vectors = np.linalg.eigh(matrix)
    return (vectors*np.sqrt(limit/np.maximum(values, limit))) @ vectors.conj().T


def circular_action(z, state, adjoint):
    result = {}
    for word, coeff in state.items():
        for i, op in enumerate(z):
            value = (op.conj().T if adjoint else op) @ coeff
            full = ((adjoint, i),)+word
            result[full] = result.get(full, 0)+value
            if word and word[0] == (not adjoint, i):
                result[word[1:]] = result.get(word[1:], 0)+value
    return result


def check_wick(rng):
    b, e, count = 2, 3, 2
    h = b/e
    z = rng.normal(size=(count, e, b)) + 1j*rng.normal(size=(count, e, b))
    z *= np.sqrt(b)/np.linalg.norm(z)
    p = sum(op.conj().T @ op for op in z)
    q = sum(op @ op.conj().T for op in z)
    cutoff = 1.1
    primed = clip(q, cutoff*h) @ z @ clip(p, cutoff)
    p1 = sum(op.conj().T @ op for op in primed)
    q1 = sum(op @ op.conj().T for op in primed)
    cross = sum(op @ y.conj().T for op, y in zip(z, primed))
    adjoint = sum(op.conj().T @ cross @ y for op, y in zip(z, primed))
    vectors = [{(): np.eye(b)}]
    for degree in range(1, 9):
        vector = circular_action(primed, vectors[-1], degree % 2 == 0)
        if degree >= 2:
            for word, value in vectors[-2].items():
                difference = vector.pop(word) - (p1 if degree % 2 == 0 else q1) @ value
                np.testing.assert_allclose(difference, 0, atol=2e-13)
        assert all(len(word) == degree for word in vector)
        vectors.append(vector)
    previous = None
    for i in range(0, 9, 2):
        current = circular_action(z, vectors[i], False)
        density = sum(a @ a.conj().T for a in vectors[i].values())
        energy = sum(np.linalg.norm(a)**2 for a in current.values())
        predicted = np.trace(p @ density)
        if i:
            odd = sum(a @ a.conj().T for a in vectors[i-1].values())
            predicted += np.trace(cross.conj().T @ cross @ odd)
            overlap = sum(np.vdot(a, current[k]) for k, a in previous.items() if k in current)
            np.testing.assert_allclose(overlap, np.trace(old_density @ adjoint), atol=2e-13)
        np.testing.assert_allclose(energy, predicted, atol=2e-13)
        previous, old_density = current, density


def main():
    exact = formal_moments(5)
    pairs = ordered = 0
    for p in range(1, 6):
        total, comparable, moments = check_pairings(p)
        pairs += total
        ordered += comparable
        assert moments == exact[p]
    print("Cyclic cuts and moment polynomials through order five", pairs, ordered)
    for den in [3, 7, 17, 29]:
        for num in range(1, den):
            check_quaternion(Fraction(num, den))
    print("Rational quaternion corrections passed for 52 fractions")
    check_inverse()
    print("Exact inverse recurrences passed for 285 parameter sets")
    rng = np.random.default_rng(6847)
    for _ in range(12):
        check_wick(rng)
    print("Free Wick vectors and Gram entries passed on 12 clipped lists")


if __name__ == "__main__":
    main()
