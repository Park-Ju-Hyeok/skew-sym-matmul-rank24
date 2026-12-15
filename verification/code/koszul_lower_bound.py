#!/usr/bin/env python3
"""Koszul flattening lower bound for the tensor T (6 x 10 x 16).

For V = F^6 (the skew factor), Phi_p : Wedge^p V (x) B*  ->  Wedge^{p+1} V (x) C,
    e_I (x) f_b  |->  sum_{a not in I}  e_I ^ e_a (x) sum_c T[a,b,c] g_c .
For a rank-one tensor u (x) v (x) w the map has rank binom(5,p) (it is "wedge with u", times a rank-one
map), hence  R(T) >= ceil( rank Phi_p / binom(5,p) )  over any field.  The rank is computed modulo the
primes 2^31-1 and 1000003; a rank mod q is a lower bound for the rank over Q, so the printed bound is
valid over Q (and over any field of characteristic 0 or q).
"""
import sys
from itertools import combinations
from math import comb, ceil
from common import *

PRIMES = (2**31 - 1, 1000003)


def rank_mod(rows, ncols, q):
    # rows: list of dict col->int ; Gaussian elimination mod q on sparse dicts
    piv = {}
    rk = 0
    for row in rows:
        row = {c: v % q for c, v in row.items() if v % q}
        while row:
            c = min(row)
            if c in piv:
                pr = piv[c]; f = row[c]
                for cc, vv in pr.items():
                    nv = (row.get(cc, 0) - f * vv) % q
                    if nv: row[cc] = nv
                    else: row.pop(cc, None)
            else:
                inv = pow(row[c], -1, q)
                piv[c] = {cc: vv * inv % q for cc, vv in row.items()}
                rk += 1
                break
    return rk


def main():
    T = [[[int(T_) for T_ in row] for row in mat] for mat in tensor()]
    n = 6
    bound = 0
    print(" p | matrix size (rows x cols) | rank (mod 2^31-1, mod 1000003) | lower bound")
    for p in range(0, 6):
        cols_idx = [(I, b) for I in combinations(range(n), p) for b in range(10)]
        rows_idx = {(J, c): k for k, (J, c) in enumerate((J, c) for J in combinations(range(n), p + 1) for c in range(16))}
        # build Phi^T as rows (one row per column of Phi) so rank is the same
        mat = []
        for I, b in cols_idx:
            row = {}
            for a in range(n):
                if a in I:
                    continue
                J = tuple(sorted(I + (a,)))
                sign = (-1) ** sum(1 for i in I if i > a)       # e_I ^ e_a = sign * e_J
                for c in range(16):
                    t = T[a][b][c]
                    if t:
                        k = rows_idx[(J, c)]
                        row[k] = row.get(k, 0) + sign * t
            mat.append(row)
        ranks = [rank_mod(mat, len(rows_idx), q) for q in PRIMES]
        rk = max(ranks)
        lb = ceil(rk / comb(5, p))
        bound = max(bound, lb)
        print(f" {p} | {len(rows_idx)} x {len(cols_idx)} | {ranks[0]}, {ranks[1]} | ceil({rk}/{comb(5, p)}) = {lb}")
    print(f"best Koszul-flattening lower bound: R(T) >= {bound}")
    return 0 if bound >= 17 else 1


if __name__ == "__main__":
    sys.exit(main())
