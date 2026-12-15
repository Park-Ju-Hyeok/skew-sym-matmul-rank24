#!/usr/bin/env python3
"""Deterministically derive the rational decomposition from the Q(sqrt 6) one, and compare it
with data/skewsym_r24_rational.json (must be identical entry by entry).

Step 1 (isotropy rescaling). For P = diag(d_0..d_3) the map
    (A, B, C) -> (P A P^T, P^{-T} B P^{-1}, P C P^{-1})
preserves C = A B, hence preserves T. With d_i = sqrt(6)^{eps_i}, eps = (0,1,1,0), rescale
    u[(i,j),r]  *= sqrt6^{ +(eps_i + eps_j) }       skew coordinate (i,j)
    v[(j,k),r]  *= sqrt6^{ -(eps_j + eps_k) }       symmetric coordinate (j,k)
    w[4i+k, r]  *= sqrt6^{ +(eps_k - eps_i) }       output coordinate (i,k)
so that the exponents sum to 0 on every nonzero T[a,b,c] and T is unchanged.
Step 2 (column rescaling). After step 1 every column u_r, v_r, w_r is either entirely rational or
entirely a rational multiple of sqrt6. Divide each "sqrt6-type" column by sqrt6 and multiply w_r by
sqrt6^{#such columns} (an even number, hence a rational factor): the product of the term is unchanged.
"""
import sys
from fractions import Fraction as F
from common import *

mul = lambda x, y: (x[0] * y[0] + 6 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
EPS = (0, 1, 1, 0)


def spow(k):  # sqrt6**k as a pair
    base = F(6) ** (abs(k) // 2)
    if abs(k) % 2 == 0:
        return (base if k >= 0 else 1 / base, F(0))
    return (F(0), base) if k >= 0 else (F(0), 1 / (6 * base))


def main():
    U, V, W = load_qsqrt6()
    e = [EPS[i] + EPS[j] for i, j in SKEW_PAIRS]
    f = [-(EPS[j] + EPS[k]) for j, k in SYM_PAIRS]
    g = [EPS[k] - EPS[i] for i in range(4) for k in range(4)]
    out = [[[None] * R for _ in range(n)] for n in (6, 10, 16)]
    for r in range(R):
        cols = [[mul(U[a][r], spow(e[a])) for a in range(6)],
                [mul(V[b][r], spow(f[b])) for b in range(10)],
                [mul(W[c][r], spow(g[c])) for c in range(16)]]
        par = []
        for col in cols:
            irr = any(x[1] != 0 for x in col)
            rat = any(x[0] != 0 for x in col)
            if irr and rat:
                print(f"term {r}: mixed column, rationalisation fails"); return 1
            par.append(int(irr))
        if sum(par) % 2:
            print(f"term {r}: odd number of sqrt6-type columns"); return 1
        fac = F(6) ** (sum(par) // 2)
        for t, col in enumerate(cols):
            if par[t]:
                col = [mul(x, (F(0), F(1, 6))) for x in col]        # x / sqrt6
            if t == 2:
                col = [mul(x, (fac, F(0))) for x in col]
            assert all(x[1] == 0 for x in col)
            for idx, x in enumerate(col):
                out[t][idx][r] = x[0]
    Ur, Vr, Wr = load_rational()
    same = (out[0] == Ur and out[1] == Vr and out[2] == Wr)
    print(f"rationalised decomposition reproduces data/skewsym_r24_rational.json exactly: {same}")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
