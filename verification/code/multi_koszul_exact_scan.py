#!/usr/bin/env python3
"""Exact exhaustive scan of 3-factor multi-Koszul flattenings for T (6,10,16).

Scans all valid index triples u=(u1,u2,u3), with
    -n_j <= u_j <= n_j-1,
and computes exact matrix ranks over Q for every candidate whose dimension
ceiling min(dim source, dim target)/rank-one-multiplier exceeds 17.

Requires SymPy and common.py in the same directory:
    python multi_koszul_exact_scan.py
"""
from itertools import combinations, product
from math import comb, ceil
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import tensor
from sympy import Integer, SparseMatrix
from sympy.polys.matrices import DomainMatrix

DIMS = (6, 10, 16)


def f(u):
    return u if u >= 0 else -u - 1


def wedge_right(I, x):
    if x in I:
        return None
    J = tuple(sorted(I + (x,)))
    sign = (-1) ** sum(1 for i in I if i > x)
    return J, sign


def factor_action(n, u, x, I):
    # u >= 0: exterior multiplication by e_x.
    # u < 0: contraction by e_x on the dual exterior power.
    if u >= 0:
        return wedge_right(I, x)
    if x not in I:
        return None
    pos = I.index(x)
    return I[:pos] + I[pos + 1:], (-1) ** pos


def build_rows(T, us):
    source_sets = [
        list(combinations(range(n), abs(u)))
        for n, u in zip(DIMS, us)
    ]
    target_sets = [
        list(combinations(range(n), abs(u + 1)))
        for n, u in zip(DIMS, us)
    ]
    source = list(product(*source_sets))
    target_index = {
        J: k for k, J in enumerate(product(*target_sets))
    }

    nonzero = [
        (a, b, c, int(T[a][b][c]))
        for a in range(6) for b in range(10) for c in range(16)
        if T[a][b][c]
    ]

    rows = []
    for I_tuple in source:
        row = {}
        for x_tuple, value in (
            ((a, b, c), value) for a, b, c, value in nonzero
        ):
            out = []
            sign = 1
            for n, u, x, I in zip(DIMS, us, x_tuple, I_tuple):
                action = factor_action(n, u, x, I)
                if action is None:
                    break
                J, s = action
                out.append(J)
                sign *= s
            else:
                col = target_index[tuple(out)]
                row[col] = row.get(col, 0) + value * sign
        rows.append(row)
    return rows, len(target_index), len(source)


def exact_rank(rows, ncols):
    entries = {
        (i, j): Integer(v)
        for i, row in enumerate(rows)
        for j, v in row.items()
        if v
    }
    matrix = SparseMatrix(len(rows), ncols, entries)
    return DomainMatrix.from_Matrix(matrix).rank()


def main():
    T = tensor()
    candidates = []
    for us in product(*(range(-n, n) for n in DIMS)):
        source_dim = 1
        target_dim = 1
        multiplier = 1
        for n, u in zip(DIMS, us):
            source_dim *= comb(n, abs(u))
            target_dim *= comb(n, abs(u + 1))
            multiplier *= comb(n - 1, f(u))

        ceiling = min(source_dim, target_dim) / multiplier
        if ceiling > 17:
            rows, ncols, nrows = build_rows(T, us)
            rank = exact_rank(rows, ncols)
            bound = ceil(rank / multiplier)
            candidates.append((bound, rank, multiplier, us, nrows, ncols, ceiling))

    candidates.sort(reverse=True)
    print("number of candidates with dimension ceiling > 17:", len(candidates))
    print("best exact multi-Koszul bounds:")
    for item in candidates[:12]:
        bound, rank, mult, us, nr, nc, ceiling = item
        print(
            f"u={us}: matrix={nr}x{nc}, exact_Q_rank={rank}, "
            f"rank-one multiplier={mult}, dimension ceiling={ceiling:g}, "
            f"bound={bound}"
        )
    print("best lower bound in the scanned multi-Koszul family:",
          candidates[0][0] if candidates else "none")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
