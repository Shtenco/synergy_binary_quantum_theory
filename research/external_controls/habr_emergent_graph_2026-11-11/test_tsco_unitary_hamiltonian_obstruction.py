#!/usr/bin/env python3
"""Exact finite-graph counterexample to unique spinor fixed state for U=exp(-iH)."""

from fractions import Fraction


def matrix_rank(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    m, n = len(a), len(a[0])
    r = 0
    for col in range(n):
        pivot = next((i for i in range(r, m) if a[i][col]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        p = a[r][col]
        a[r] = [x / p for x in a[r]]
        for i in range(m):
            if i != r and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == m:
            break
    return r


def main():
    n = 10
    offsets = {1, 2, 3, 7, 8, 9}
    adjacency = [
        [int(((j - i) % n) in offsets) for j in range(n)]
        for i in range(n)
    ]
    laplacian = [
        [(6 if i == j else 0) - adjacency[i][j] for j in range(n)]
        for i in range(n)
    ]

    # Exact graph facts: L is symmetric, rows sum to zero, rank is n-1.
    assert all(laplacian[i][j] == laplacian[j][i]
               for i in range(n) for j in range(n))
    assert all(sum(row) == 0 for row in laplacian)
    assert matrix_rank(laplacian) == 9

    # H=L tensor I_2 is Hermitian. Its kernel has dimension two.
    # The two independent constant spinors are exact zero modes.
    e1 = [(1, 0) for _ in range(n)]
    e2 = [(0, 1) for _ in range(n)]
    for psi in (e1, e2):
        for i in range(n):
            value0 = sum(laplacian[i][j] * psi[j][0] for j in range(n))
            value1 = sum(laplacian[i][j] * psi[j][1] for j in range(n))
            assert (value0, value1) == (0, 0)
    spinor_nullity = 2 * (n - matrix_rank(laplacian))
    assert spinor_nullity == 2

    # For H psi=0, exp(-iH)psi=psi exactly, independently of numerical
    # matrix-exponential approximations. e1 and e2 are not phase multiples.
    assert e1 != e2
    print("PASS")
    print("graph_laplacian_rank=9; scalar_kernel_dimension=1")
    print("H=L tensor I2; H_is_Hermitian=PASS")
    print("zero_energy_fixed_subspace_dimension=2")
    print("projective_fixed_ray_family=CP1")
    print("unique_nonzero_fixed_vector=FALSE")


if __name__ == "__main__":
    main()
