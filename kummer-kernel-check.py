#!/usr/bin/env python3
"""Exact lattice and rank checks for the Fourier--McKay worked example.

Identification: admin@cosmosgeek.org; b321014@iiit-bh.ac.in.
Prepared with AI assistance from OpenAI ChatGPT.

Run: python3 kummer-kernel-check.py
Only the Python standard library is used. No files are written.
These checks certify the displayed finite arithmetic, not the geometric
Fourier--Mukai, McKay, linearization, or stability theorems in the note.
"""

from fractions import Fraction
from math import factorial
import json


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def zero(n):
    return [[0] * n for _ in range(n)]


def transpose(a):
    return [list(r) for r in zip(*a)]


def mul(a, b):
    assert len(a[0]) == len(b)
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt]
            for row in a]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def block(a, b, c, d):
    return [x + y for x, y in zip(a, b)] + [x + y for x, y in zip(c, d)]


def det_bareiss(matrix):
    """Fraction-free elimination, independent of the eigenvalue formula."""
    a = [row[:] for row in matrix]
    n = len(a)
    if n == 0:
        return 1
    sign, previous = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            pivot_row = next((i for i in range(k + 1, n) if a[i][k]), None)
            if pivot_row is None:
                return 0
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = pivot * a[i][j] - a[i][k] * a[k][j]
                quotient, remainder = divmod(numerator, previous)
                assert remainder == 0
                a[i][j] = quotient
        for i in range(k + 1, n):
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def inverse(a):
    """Exact Gauss--Jordan inversion."""
    n = len(a)
    aug = [[Fraction(x) for x in row + identity]
           for row, identity in zip(a, eye(n))]
    for k in range(n):
        pivot = next(i for i in range(k, n) if aug[i][k])
        aug[k], aug[pivot] = aug[pivot], aug[k]
        divisor = aug[k][k]
        aug[k] = [x / divisor for x in aug[k]]
        for i in range(n):
            if i != k:
                factor = aug[i][k]
                aug[i] = [x - factor * y for x, y in zip(aug[i], aug[k])]
    assert [row[:n] for row in aug] == eye(n)
    return [row[n:] for row in aug]


def quotient_permutation(n, permutation):
    """y_i' - y_N' in coordinates y_N=0; permutation is a pullback list."""
    m = n - 1
    rows = eye(m) + [[0] * m]
    return [[rows[permutation[i]][j] - rows[permutation[-1]][j]
             for j in range(m)] for i in range(m)]


def roots(n):
    rows = eye(n - 1) + [[0] * (n - 1)]
    return [[x - y for x, y in zip(rows[i], rows[j])]
            for i in range(n) for j in range(i + 1, n)]


def normalize_slope(f, m):
    """Magni's symmetric-homomorphism formula, in principal coordinates."""
    f1 = [r[:m] for r in f[:m]]
    f2 = [r[m:] for r in f[:m]]
    f4 = [r[m:] for r in f[m:]]
    bi = inverse(f2)
    return block(mul(bi, f1), scale(-1, bi),
                 scale(-1, transpose(bi)), mul(f4, bi))


def check_n(n):
    m = n - 1
    identity, zeros = eye(m), zero(m)
    b = [[n * int(i == j) - 1 for j in range(m)] for i in range(m)]
    root_rows = roots(n)
    gram = mul(transpose(root_rows), root_rows)
    assert gram == b
    determinant = det_bareiss(gram)
    assert determinant == n ** (n - 2)
    expected_inverse = [[Fraction(int(i == j) + 1, n)
                         for j in range(m)] for i in range(m)]
    bi = inverse(b)
    assert bi == expected_inverse
    assert mul(b, bi) == identity

    signed_roots = {tuple(r) for r in root_rows}
    signed_roots |= {tuple(-x for x in r) for r in root_rows}
    generators = []
    for k in range(n - 1):
        perm = list(range(n))
        perm[k], perm[k + 1] = perm[k + 1], perm[k]
        t = quotient_permutation(n, perm)
        assert mul(mul(transpose(t), b), t) == b
        assert mul(t, t) == identity
        assert {tuple(r) for r in mul(root_rows, t)} <= signed_roots
        generators.append(t)
    for i, s in enumerate(generators):
        for j, t in enumerate(generators):
            if abs(i - j) == 1:
                assert mul(mul(s, t), s) == mul(mul(t, s), t)
            elif abs(i - j) > 1:
                assert mul(s, t) == mul(t, s)

    omega = block(zeros, identity, scale(-1, identity), zeros)
    f_plus = block(identity, b, zeros, identity)
    f_minus = block(identity, scale(-1, b), zeros, identity)
    assert mul(f_plus, f_minus) == eye(2 * m)
    for f in (f_plus, f_minus):
        assert mul(mul(transpose(f), omega), f) == omega
    g_plus = normalize_slope(f_plus, m)
    g_minus = normalize_slope(f_minus, m)
    difference = [row + [-x for x in row] for row in identity]
    fourier_slope = scale(-1, mul(mul(transpose(difference), bi), difference))
    assert g_minus == scale(-1, g_plus) == fourier_slope

    chi = determinant ** 2
    rank = factorial(n) * chi
    assert rank == factorial(n) * n ** (2 * n - 4)
    return {"N": n, "dimension": 2 * n - 2, "determinant": determinant,
            "chi_M": chi, "rank_C": rank,
            "adjacent_generators_checked": len(generators)}


def wrong_dual_witness():
    n = 4
    t = quotient_permutation(n, [3, 1, 2, 0])
    assert t == [[-1, 0, 0], [-1, 1, 0], [-1, 0, 1]]
    b = [[4 * int(i == j) - 1 for j in range(3)] for i in range(3)]
    wrong = [[int(i == j) + 1 for j in range(3)] for i in range(3)]
    transformed_wrong = mul(mul(transpose(t), wrong), t)
    assert mul(mul(transpose(t), b), t) == b
    assert transformed_wrong == [[12, -4, -4], [-4, 2, 1], [-4, 1, 2]]
    assert transformed_wrong != wrong
    assert (det_bareiss(b), det_bareiss(wrong)) == (16, 4)
    return {"N": 4, "transposition_14": t,
            "correct_invariance": True, "wrong_invariance": False,
            "transformed_wrong_matrix": transformed_wrong,
            "correct_rank": 24 * 16 ** 2, "wrong_rank": 24 * 4 ** 2}


def main():
    rows = [check_n(n) for n in range(3, 11)]
    expected = {3: 54, 4: 6144, 5: 1875000, 6: 1209323520}
    for row in rows:
        if row["N"] in expected:
            assert row["rank_C"] == expected[row["N"]]
    result = {"all_exact_checks_passed": True,
              "scope": "finite lattice, sign and rank checks; geometry is proved in the note",
              "cases": rows, "wrong_dual_witness": wrong_dual_witness()}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
