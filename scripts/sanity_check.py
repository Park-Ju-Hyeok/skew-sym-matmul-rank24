#!/usr/bin/env python3
"""Floating-point sanity check (NOT a certificate; see verification/code/verify_rational.py).

Applies the stored rank-24 algorithm to random real matrices with ordinary floats and compares with A@B.
Also prints the multiplication counts: 24 (this algorithm) versus 42 (distinct products of the naive
structured formula) versus 64 (schoolbook 4x4).
"""
import json, random
from pathlib import Path

d = json.load(open(Path(__file__).resolve().parents[1] / "data" / "skewsym_r24_rational.json"))
from fractions import Fraction
U, V, W = ([[float(Fraction(s)) for s in row] for row in d[k]] for k in "UVW")
SK = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
SY = [(i, j) for i in range(4) for j in range(i, 4)]
rnd = random.Random(1)
worst = 0.0
for _ in range(1000):
    x = [rnd.uniform(-1, 1) for _ in range(6)]
    y = [rnd.uniform(-1, 1) for _ in range(10)]
    A = [[0.0] * 4 for _ in range(4)]; B = [[0.0] * 4 for _ in range(4)]
    for v, (i, j) in zip(x, SK): A[i][j], A[j][i] = v, -v
    for v, (i, j) in zip(y, SY): B[i][j] = B[j][i] = v
    C = [sum(A[i][k] * B[k][j] for k in range(4)) for i in range(4) for j in range(4)]
    out = [0.0] * 16
    for r in range(24):
        p = sum(U[a][r] * x[a] for a in range(6)) * sum(V[b][r] * y[b] for b in range(10))
        for c in range(16): out[c] += p * W[c][r]
    worst = max(worst, max(abs(o - e) for o, e in zip(out, C)))
print(f"worst abs error over 1000 random float products: {worst:.2e}")
print("multiplications: 24 (this algorithm) | 42 (naive structured; count from earlier notes, not recomputed here) | 64 (schoolbook 4x4)")
