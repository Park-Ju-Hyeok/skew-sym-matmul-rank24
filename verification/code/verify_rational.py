#!/usr/bin/env python3
"""EXACT check of the rank-24 decomposition over Q (fractions.Fraction, no floating point).

1. All 6*10*16 = 960 coefficient identities  sum_r U[a,r] V[b,r] W[c,r] == T[a,b,c].
2. 2000 random rational (A, B): the 24-product formula equals A@B exactly.
Exit code 0 only if everything matches.
"""
import random, sys
from fractions import Fraction as F
from common import *


def multiply_24(x, y, data):
    U, V, W = data
    out = [F(0)] * 16
    for r in range(R):
        p = sum(U[a][r] * x[a] for a in range(6)) * sum(V[b][r] * y[b] for b in range(10))
        for c in range(16):
            out[c] += p * W[c][r]
    return out


def main():
    U, V, W = data = load_rational()
    assert len(U) == 6 and len(V) == 10 and len(W) == 16 and all(len(r) == R for r in U + V + W)
    T = tensor()
    bad = 0
    for a in range(6):
        for b in range(10):
            pr = [U[a][r] * V[b][r] for r in range(R)]
            for c in range(16):
                if sum(pr[r] * W[c][r] for r in range(R)) != T[a][b][c]:
                    bad += 1
    print(f"tensor identities over Q: {960 - bad}/960 exact")
    rnd = random.Random(0)
    ok = True
    for _ in range(2000):
        x = [F(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(6)]
        y = [F(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(10)]
        AB = matmul(skew_matrix(x), sym_matrix(y))
        if multiply_24(x, y, data) != [AB[i][j] for i in range(4) for j in range(4)]:
            ok = False
            break
    print(f"2000 random exact products == A@B: {ok}")
    nnz = sum(1 for M in data for row in M for v in row if v != 0)
    den = max(v.denominator for M in data for row in M for v in row)
    print(f"rank {R} | nonzero entries {nnz} | max denominator {den}")
    return 0 if bad == 0 and ok else 1


if __name__ == "__main__":
    sys.exit(main())
