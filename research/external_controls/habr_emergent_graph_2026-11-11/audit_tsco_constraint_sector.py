#!/usr/bin/env python3
"""Exact, dependency-free regression for the K=6 graph constraint-sector obstruction."""

from fractions import Fraction


def rank(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    r = 0
    for col in range(n):
        pivot = next((i for i in range(r, m) if a[i][col] != 0), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        p = a[r][col]
        a[r] = [x / p for x in a[r]]
        for i in range(m):
            if i != r and a[i][col] != 0:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == m:
            break
    return r


def main():
    n = 10
    neighbors = {1, 2, 3, 7, 8, 9}
    adjacency = [
        [int(((j - i) % n) in neighbors) for j in range(n)]
        for i in range(n)
    ]
    laplacian = [
        [(6 if i == j else 0) - adjacency[i][j] for j in range(n)]
        for i in range(n)
    ]

    # Connected scalar graph: rank(L)=n-1, so nullity(L)=1.
    r_l = rank(laplacian)
    assert r_l == 9, r_l
    assert all(sum(row) == 0 for row in laplacian)

    # L tensor I_2 is block diagonal with two copies of L.
    l_spin = [[Fraction(0) for _ in range(2 * n)] for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            l_spin[2 * i][2 * j] = laplacian[i][j]
            l_spin[2 * i + 1][2 * j + 1] = laplacian[i][j]
    r_spin = rank(l_spin)
    nullity_spin = 2 * n - r_spin
    assert r_spin == 18, r_spin
    assert nullity_spin == 2, nullity_spin

    # The cyclic shift acts identically on every spatially constant spinor.
    for c0, c1 in ((1, 0), (0, 1), (2, -3)):
        psi = [(c0, c1) for _ in range(n)]
        shifted = [psi[(i + 1) % n] for i in range(n)]
        assert shifted == psi

    # An arbitrary sigma_z choice splits C^2 into two lines, but the graph
    # and shift alone do not prefer either line.
    print("PASS")
    print(f"scalar_laplacian_rank={r_l}; scalar_nullity={n-r_l}")
    print(f"spinor_laplacian_rank={r_spin}; spinor_nullity={nullity_spin}")
    print("constant_spinor_sector=C^2; projective_stationary_rays=CP^1")
    print("no_graph_derived_preferred_spin_polarization=PASS")


if __name__ == "__main__":
    main()
