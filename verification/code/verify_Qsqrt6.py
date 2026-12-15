#!/usr/bin/env python3
"""EXACT check of the intermediate decomposition over Q(sqrt 6).

Numbers are pairs (a, b) = a + b*sqrt(6) with a, b in Q (Fractions); sqrt(6)^2 = 6.
"""
import sys
from fractions import Fraction as F
from common import *

mul = lambda x, y: (x[0] * y[0] + 6 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
add = lambda x, y: (x[0] + y[0], x[1] + y[1])


def main():
    U, V, W = load_qsqrt6()
    T = tensor()
    bad = 0
    for a in range(6):
        for b in range(10):
            pr = [mul(U[a][r], V[b][r]) for r in range(R)]
            for c in range(16):
                s = (F(0), F(0))
                for r in range(R):
                    s = add(s, mul(pr[r], W[c][r]))
                if s != (T[a][b][c], F(0)):
                    bad += 1
    print(f"tensor identities over Q(sqrt6): {960 - bad}/960 exact")
    nirr = sum(1 for M in (U, V, W) for row in M for e in row if e[1] != 0)
    nnz = sum(1 for M in (U, V, W) for row in M for e in row if e != (0, 0))
    print(f"nonzero entries {nnz}, of which involve sqrt(6): {nirr}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
