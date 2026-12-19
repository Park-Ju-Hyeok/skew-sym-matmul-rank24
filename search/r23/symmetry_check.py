"""Floating-point test [H]: does the stored 24-term set have a nontrivial signed-permutation symmetry?

A signed permutation P acts on a decomposition by (u,v,w) -> (F_A^T u, F_B^T v, F_C^{-1} w), where F_A, F_B, F_C are
the matrices of A->PAP^T, B->P^-T B P^-1, C->PCP^-1 in the coordinates of the paper (u,v are functionals, w a vector).
P is a symmetry if the 24 terms are permuted up to scalar multiples of each factor.  Only the 384 signed permutations
are tested, at this one point of its GL_4 orbit.  Expected output: only +I and -I (which act trivially).
"""
import itertools, json
from fractions import Fraction
from pathlib import Path
import numpy as np
from eq import action
d = json.load(open(Path(__file__).resolve().parents[2] / "data" / "skewsym_r24_rational.json"))
U, V, W = (np.array([[float(Fraction(s)) for s in row] for row in d[k]]) for k in "UVW")
R = U.shape[1]
def cosr(a, b): return abs(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b))
def is_sym(P):
    Gu, Gv, Gw = action(P); used = set()
    for r in range(R):
        a, b, c = Gu @ U[:, r], Gv @ V[:, r], Gw @ W[:, r]
        f = next((q for q in range(R) if q not in used and cosr(a, U[:, q]) > 1 - 1e-9
                  and cosr(b, V[:, q]) > 1 - 1e-9 and cosr(c, W[:, q]) > 1 - 1e-9), None)
        if f is None: return False
        used.add(f)
    return True
hits = []
for perm in itertools.permutations(range(4)):
    for sg in itertools.product([1, -1], repeat=4):
        P = np.zeros((4, 4))
        for i in range(4): P[perm[i], i] = sg[i]
        if is_sym(P): hits.append((perm, sg))
print("signed-permutation symmetries of the 24-term set:", hits)
