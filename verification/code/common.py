"""Shared conventions and helpers (Python standard library only).

A = sum_a x[a] K_a,  K_(i,j) = E_ij - E_ji,  (i,j) in SKEW_PAIRS      (6 coordinates)
B = sum_b y[b] S_b,  S_(i,j) = E_ij + E_ji (i<j), S_(i,i) = E_ii,   (i,j) in SYM_PAIRS (10 coordinates)
C = A @ B,  output coordinate c = 4*i + j                             (16 entries, trace always 0)
Decomposition: C[c] = sum_r (U[:,r].x) (V[:,r].y) W[c,r],  r = 0..R-1.
"""
import json
from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "data"
SKEW_PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
SYM_PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]
R = 24


def load_rational(path=None):
    d = json.load(open(path or DATA / "skewsym_r24_rational.json"))
    return tuple([[F(s) for s in row] for row in d[k]] for k in ("U", "V", "W"))


def load_qsqrt6(path=None):
    """Entries are pairs (a, b) meaning a + b*sqrt(6), a, b in Q."""
    d = json.load(open(path or DATA / "skewsym_r24_Qsqrt6.json"))
    return tuple([[(F(e[0]), F(e[1])) for e in row] for row in d[k]] for k in ("U", "V", "W"))


def skew_matrix(x):
    A = [[F(0)] * 4 for _ in range(4)]
    for v, (i, j) in zip(x, SKEW_PAIRS):
        A[i][j], A[j][i] = v, -v
    return A


def sym_matrix(y):
    B = [[F(0)] * 4 for _ in range(4)]
    for v, (i, j) in zip(y, SYM_PAIRS):
        B[i][j] = v
        B[j][i] = v
    return B


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def tensor():
    """T[a][b][c] built directly from the definition A@B (6 x 10 x 16, integer entries)."""
    T = [[[F(0)] * 16 for _ in range(10)] for _ in range(6)]
    for a in range(6):
        xa = [F(int(i == a)) for i in range(6)]
        for b in range(10):
            yb = [F(int(i == b)) for i in range(10)]
            M = matmul(skew_matrix(xa), sym_matrix(yb))
            for c in range(16):
                T[a][b][c] = M[c // 4][c % 4]
    return T
