#!/usr/bin/env python3
"""Exact-data multi-Koszul flattening certificate for T in Q^6 x Q^10 x Q^16.

Computes K_(5,7,0)(T):
  Λ^5 A ⊗ Λ^7 B  ->  Λ^6 A ⊗ Λ^8 B ⊗ C.

For a decomposable tensor a⊗b⊗c, its matrix rank is
  binom(5,5) * binom(9,7) * binom(15,0) = 36.
Thus rank(K_(5,7,0)(T)) >= 615 implies tensor rank(T) >= ceil(615/36)=18.

Run with common.py in the same directory:
    python multi_koszul_18.py
"""
from itertools import combinations
from math import comb, ceil
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import tensor

PRIMES = (2**31 - 1, 1_000_003)
U = (5, 7, 0)


def rank_mod(rows, q):
    """Sparse Gaussian elimination over F_q; rows are dicts col -> integer."""
    pivots = {}
    rank = 0
    for source in rows:
        row = {j: v % q for j, v in source.items() if v % q}
        while row:
            j = min(row)
            if j in pivots:
                pivot = pivots[j]
                factor = row[j]
                for k, value in pivot.items():
                    new_value = (row.get(k, 0) - factor * value) % q
                    if new_value:
                        row[k] = new_value
                    else:
                        row.pop(k, None)
            else:
                inverse = pow(row[j], -1, q)
                pivots[j] = {k: value * inverse % q for k, value in row.items()}
                rank += 1
                break
    return rank


def wedge_right(I, x):
    """Return I∧e_x in the ordered exterior basis, or None if zero."""
    if x in I:
        return None
    J = tuple(sorted(I + (x,)))
    sign = (-1) ** sum(1 for i in I if i > x)
    return J, sign


def build_matrix_rows(T):
    # Source basis: Λ^5 A ⊗ Λ^7 B ⊗ Λ^0 C.
    # Target basis: Λ^6 A ⊗ Λ^8 B ⊗ Λ^1 C.
    A_src = list(combinations(range(6), 5))
    B_src = list(combinations(range(10), 7))
    C_src = [()]
    A_dst = list(combinations(range(6), 6))
    B_dst = list(combinations(range(10), 8))
    C_dst = list(combinations(range(16), 1))

    target_index = {
        (I, J, K): n
        for n, (I, J, K) in enumerate(
            (I, J, K) for I in A_dst for J in B_dst for K in C_dst
        )
    }

    nonzero = [
        (a, b, c, int(T[a][b][c]))
        for a in range(6)
        for b in range(10)
        for c in range(16)
        if T[a][b][c]
    ]

    rows = []
    for I in A_src:
        for J in B_src:
            for K in C_src:
                row = {}
                for a, b, c, value in nonzero:
                    out_a = wedge_right(I, a)
                    if out_a is None:
                        continue
                    out_b = wedge_right(J, b)
                    if out_b is None:
                        continue
                    out_c = wedge_right(K, c)
                    if out_c is None:
                        continue

                    I2, s_a = out_a
                    J2, s_b = out_b
                    K2, s_c = out_c
                    col = target_index[(I2, J2, K2)]
                    row[col] = row.get(col, 0) + value * s_a * s_b * s_c
                rows.append(row)

    return rows, len(target_index)


def main():
    T = tensor()
    rows, ncols = build_matrix_rows(T)
    expected_rows = comb(6, 5) * comb(10, 7)
    expected_cols = comb(6, 6) * comb(10, 8) * comb(16, 1)
    assert len(rows) == expected_rows == 720
    assert ncols == expected_cols == 720

    ranks = [rank_mod(rows, q) for q in PRIMES]
    certified_rank_lower = max(ranks)
    rank_one_multiplier = comb(5, 5) * comb(9, 7) * comb(15, 0)
    lower_bound = ceil(certified_rank_lower / rank_one_multiplier)

    print("K_(5,7,0)(T) dimensions:", f"{len(rows)} x {ncols}")
    print("rank modulo primes:", *ranks)
    print("rank-one multiplier:", rank_one_multiplier)
    print(
        f"certified lower bound: R_Q(T) >= "
        f"ceil({certified_rank_lower}/{rank_one_multiplier}) = {lower_bound}"
    )
    return 0 if lower_bound >= 18 else 1


if __name__ == "__main__":
    raise SystemExit(main())
