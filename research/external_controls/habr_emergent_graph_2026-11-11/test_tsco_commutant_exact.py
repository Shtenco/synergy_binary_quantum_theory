#!/usr/bin/env python3
"""Exact dependency-free commutant dimensions for the K=6 circulant toy graph."""

from fractions import Fraction


def commutator_map_rank(matrix):
    n = len(matrix)
    rows = []
    # Unknowns are X[a,b], flattened as a*n+b.
    for i in range(n):
        for j in range(n):
            row = [Fraction(0) for _ in range(n * n)]
            for a in range(n):
                row[i * n + a] += Fraction(matrix[a][j])
                row[a * n + j] -= Fraction(matrix[i][a])
            rows.append(row)

    pivots = {}
    for row in rows:
        row = row[:]
        while True:
            pivot = next((k for k, value in enumerate(row) if value), None)
            if pivot is None:
                break
            if pivot in pivots:
                factor = row[pivot]
                basis = pivots[pivot]
                row = [x - factor * y for x, y in zip(row, basis)]
            else:
                factor = row[pivot]
                row = [x / factor for x in row]
                pivots[pivot] = row
                break
    return len(pivots)


def main():
    n = 10
    offsets = {1, 2, 3, 7, 8, 9}
    adjacency = [
        [int(((j - i) % n) in offsets) for j in range(n)]
        for i in range(n)
    ]
    shift = [
        [int(j == (i + 1) % n) for j in range(n)]
        for i in range(n)
    ]
    laplacian = [
        [(6 if i == j else 0) - adjacency[i][j] for j in range(n)]
        for i in range(n)
    ]

    rank_a = commutator_map_rank(adjacency)
    rank_s = commutator_map_rank(shift)
    dim_comm_a = n * n - rank_a
    dim_comm_s = n * n - rank_s

    assert rank_a == 82, rank_a
    assert dim_comm_a == 18, dim_comm_a
    assert rank_s == 90, rank_s
    assert dim_comm_s == 10, dim_comm_s

    # Since A and S commute, the joint commutant of {A,S} is the
    # commutant of S: A is already a polynomial in S and S^{-1}.
    assert all(
        sum(shift[i][k] * adjacency[k][j] for k in range(n))
        == sum(adjacency[i][k] * shift[k][j] for k in range(n))
        for i in range(n) for j in range(n)
    )

    # Connected graph: exact rank L=9, so scalar harmonic kernel is 1D.
    rank_l = commutator_map_rank(laplacian)  # rank of commutator map is not rank(L)
    # Compute rank(L) itself by exact row reduction.
    def matrix_rank(matrix):
        a = [[Fraction(x) for x in row] for row in matrix]
        m, cols = len(a), len(a[0])
        r = 0
        for col in range(cols):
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

    rank_laplacian = matrix_rank(laplacian)
    assert rank_laplacian == 9, rank_laplacian
    assert all(sum(row) == 0 for row in laplacian)

    # Spinor lifts: commutant dimensions multiply by 2^2 because
    # each scalar commuting block may carry an arbitrary 2x2 internal map.
    assert 4 * dim_comm_a == 72
    assert 4 * dim_comm_s == 40

    print("PASS")
    print(f"rank(commutator_A6)={rank_a}; dim_commutant_A6={dim_comm_a}")
    print(f"rank(commutator_shift)={rank_s}; dim_commutant_shift={dim_comm_s}")
    print(f"rank(L)={rank_laplacian}; scalar_harmonic_nullity={n-rank_laplacian}")
    print("spinor_commutant_A6=72; spinor_commutant_shift=40")
    print("joint_commutant(A6,shift)=10; shift resolves spatial +/-k degeneracy")


if __name__ == "__main__":
    main()
