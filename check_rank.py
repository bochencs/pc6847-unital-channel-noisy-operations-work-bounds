"""Finite algebra checks for RANK-SHARP and JACOBI. Requires NumPy."""

from collections import Counter
from itertools import product

import numpy as np


def multiply_letter(word, label, adjoint, right=False):
    creation = (label, adjoint)
    annihilation = (label, not adjoint)
    if right:
        yield word + (creation,)
        if word and word[-1] == annihilation:
            yield word[:-1]
    else:
        yield (creation,) + word
        if word and word[0] == annihilation:
            yield word[1:]


def check_right_action(rank, depth):
    alphabet = list(product(range(rank), [False, True]))
    checks = 0
    for d in range(depth + 1):
        for word in product(alphabet, repeat=d):
            for left, right in product(alphabet, repeat=2):
                left_first = Counter(
                    final
                    for v in multiply_letter(word, *left)
                    for final in multiply_letter(v, *right, right=True)
                )
                right_first = Counter(
                    final
                    for v in multiply_letter(word, *right, right=True)
                    for final in multiply_letter(v, *left)
                )
                assert left_first == right_first
                checks += 1
    return checks


def check_marked_word(matrices, order):
    # Work with unscaled X. The marked operator is r D, so no division
    # is needed. Integer matrix products stay small in these examples.
    size = matrices[0].shape[0]
    vector = {(): np.eye(size, dtype=np.int64)}
    moments = [vector[()]]
    for degree in range(1, order + 1):
        for adjoint in (True, False):
            new_vector = {}
            for word, coefficient in vector.items():
                for label, matrix in enumerate(matrices):
                    factor = (matrix.T if adjoint else matrix) @ coefficient
                    for new_word in multiply_letter(word, label, adjoint):
                        # Larger lengths cannot return to the vacuum within
                        # 2*order + 2 total positions, including the mark.
                        if len(new_word) <= order + 1:
                            new_vector[new_word] = new_vector.get(new_word, 0) + factor
            vector = new_vector
        moments.append(vector[()])
        marked = sum(
            vector.get(((i, False), (i, True)), 0)
            for i in range(len(matrices))
        )
        predicted = sum(
            moments[j] @ moments[degree - j] for j in range(degree)
        )
        np.testing.assert_array_equal(marked, predicted)


def check_doubled_list(rng, dimension, rank):
    raw = rng.normal(size=(rank, dimension, dimension))
    raw = raw + 1j * rng.normal(size=raw.shape)
    identity = np.eye(dimension)

    def function(matrix, weight):
        values, vectors = np.linalg.eigh(matrix)
        return (vectors * weight(values)) @ vectors.conj().T

    column = sum(v.conj().T @ v for v in raw)
    row = sum(v @ v.conj().T for v in raw)
    left = function(row, lambda x: np.maximum(1, x) ** (-0.5))
    right = function(column, lambda x: np.maximum(1, x) ** (-0.5))
    clipped = left @ raw @ right
    deficit_b = identity - sum(v.conj().T @ v for v in clipped)
    deficit_c = identity - sum(v @ v.conj().T for v in clipped)
    zero = np.zeros_like(identity)
    doubled = [np.block([[v, zero], [zero, v.conj().T]]) for v in clipped]
    doubled.append(np.block([
        [zero, function(deficit_c, lambda x: np.sqrt(np.maximum(x, 0)))],
        [function(deficit_b, lambda x: np.sqrt(np.maximum(x, 0))), zero],
    ]))
    np.testing.assert_allclose(sum(v.conj().T @ v for v in doubled),
                               np.eye(2 * dimension), atol=2e-13)
    np.testing.assert_allclose(sum(v @ v.conj().T for v in doubled),
                               np.eye(2 * dimension), atol=2e-13)
    assert np.linalg.norm(deficit_c - deficit_b) > 1e-4


def check_compressions(rng, n, m, rank, bath, output):
    columns = rng.normal(size=(m * rank, n)) + 1j * rng.normal(size=(m * rank, n))
    rows = rng.normal(size=(rank * bath, output)) + 1j * rng.normal(size=(rank * bath, output))
    j = np.kron(np.linalg.qr(columns)[0], np.eye(bath))
    w = np.kron(np.eye(m), np.linalg.qr(rows)[0].conj().T)
    p = j @ j.conj().T
    q = output / (rank * bath)
    column = j.conj().T @ w.conj().T @ w @ j
    row = w @ p @ w.conj().T
    t = 2.3
    identity = np.eye(len(p))
    root = identity + (np.sqrt(1 + t) - 1) * p
    inverse = identity + (1 / np.sqrt(1 + t) - 1) * p
    projection = np.linalg.pinv(w @ root) @ w @ root
    np.testing.assert_allclose(j.conj().T @ projection @ j,
                               (1 + t) * column @ np.linalg.inv(np.eye(len(column)) + t * column),
                               atol=2e-13)
    before_trace = t * row @ np.linalg.inv(np.eye(len(row)) + t * row)
    row_trace = np.einsum("ijaj->ia", before_trace.reshape(m, output, m, output)) / output
    product = (t / q) * p @ inverse @ projection @ inverse
    after_trace = np.einsum("ijaj->ia", product.reshape(m, rank * bath, m, rank * bath))
    np.testing.assert_allclose(after_trace / (rank * bath), row_trace, atol=2e-13)


def check_ratios(k, retained):
    h = 1 / k
    for u in [0.01, 0.5, 1, 2, 31]:
        for reverse in (False, True):
            p, q = (retained, retained / k) if reverse else (retained / k, retained)
            t = 1 / (max(p, q) * u * u)
            lower, upper = 0., 1 / (1 - q)
            for _ in range(80):
                middle = (lower + upper) * 0.5
                value = (1 - p) * middle / (1 + middle)
                value += p * (1 + t) * middle / (1 + (1 + t) * middle)
                if value < q:
                    lower = middle
                else:
                    upper = middle
            a = t * middle / (1 + (1 + t) * middle)
            if reverse:
                a *= p / q
            np.testing.assert_allclose(
                u * u * a * (1 - min(p, q) * a), (1 - a) * (1 - h * a), atol=2e-14,
            )


def main():
    checks = check_right_action(3, 4)
    print(f"Left and right commutators on the word basis: {checks}")
    matrices = [
        np.array([[1, -1], [0, 1], [1, 0], [0, -1]]),
        np.array([[1, 0], [1, 1], [-1, 0], [1, 1]]),
    ]
    for direction in [matrices, [v.T for v in matrices]]:
        check_marked_word(direction, 8)
    print("Marked word resolvent coefficients through degree 8 in both orientations")
    rng = np.random.default_rng(6847)
    for dimension, rank in product(range(2, 10), [2, 3, 5]):
        check_doubled_list(rng, dimension, rank)
    print("Doubled lists with distinct deficits: 24")
    for n, m, rank, bath, output in [(2, 4, 3, 2, 5), (4, 2, 3, 3, 1), (3, 3, 6, 2, 11)]:
        check_compressions(rng, n, m, rank, bath, output)
    print("Finite projection formulas in two orientations on 3 examples")
    for k, retained in product([1, 2, 4, 64], [0.01, 0.25, 0.5, 0.99]):
        check_ratios(k, retained)
    print("Projection resolvent scalar identities: 160")


if __name__ == "__main__":
    main()
