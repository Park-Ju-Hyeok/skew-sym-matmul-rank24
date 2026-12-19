"""Local rigidity of the rank-24 decomposition (Python standard library only).

Claim checked (exact arithmetic / exact rank mod a prime):
  Let J be the Jacobian of (U,V,W) -> sum_r U_r (x) V_r (x) W_r at the stored rational solution.
  (a) the 48 per-term scalings and the 16 gl_4 generators lie in ker J exactly (Fractions);
  (b) they span a space of dimension 63 (rank mod p, a lower bound for the rank over Q);
  (c) rank J mod p = 768 - 63, so dim ker J <= 63 over Q (rank mod p <= rank over Q).
Hence dim ker J = 63 over Q: the solution is, to first order, an orbit of GL_4 x (per-term scalings).
Same computation with the zero pattern frozen (only the 379 nonzero entries vary): the 48 per-term scalings
and the 4 diagonal gl_4 generators (the torus diag(d_0..d_3)) span dimension 51, and dim ker J_pattern <= 51.
Hence the pattern-restricted solution set is, near the stored point, one orbit of (per-term scalings) x (torus).
Action used: (A,B,C) -> (XA+AX^T, -X^T B - B X, XC - CX); u,v are functionals (dual), w a vector.
"""
import sys
from fractions import Fraction as F
from common import load_rational, SKEW_PAIRS, SYM_PAIRS, skew_matrix, sym_matrix, matmul

P = 1000003
R = 24
U, V, W = load_rational()
nU, nV, nW = 6, 10, 16
NV = (nU + nV + nW) * R
def iU(a, r): return a * R + r
def iV(b, r): return nU * R + b * R + r
def iW(c, r): return (nU + nV) * R + c * R + r

# Jacobian rows (a,b,c): sparse dict col -> Fraction
rows = []
for a in range(nU):
    for b in range(nV):
        for c in range(nW):
            row = {}
            for r in range(R):
                vw, uw, uv = V[b][r] * W[c][r], U[a][r] * W[c][r], U[a][r] * V[b][r]
                if vw: row[iU(a, r)] = vw
                if uw: row[iV(b, r)] = uw
                if uv: row[iW(c, r)] = uv
            if row: rows.append(row)

def rank_mod(vectors, p=P):
    piv, rk = {}, 0
    for v in vectors:
        r = {k: (x.numerator * pow(x.denominator, -1, p)) % p for k, x in v.items()}
        r = {k: x for k, x in r.items() if x}
        while r:
            k = min(r)
            if k in piv:
                f = r[k]
                for kk, vv in piv[k].items():
                    nv = (r.get(kk, 0) - f * vv) % p
                    if nv: r[kk] = nv
                    else: r.pop(kk, None)
            else:
                inv = pow(r[k], -1, p)
                piv[k] = {kk: vv * inv % p for kk, vv in r.items()}
                rk += 1
                break
    return rk

# --- gauge generators (exact) ---
gens = []
for r in range(R):                      # per-term scalings (theta_r, phi_r)
    g1, g2 = {}, {}
    for a in range(nU):
        if U[a][r]: g1[iU(a, r)] = U[a][r]
    for b in range(nV):
        if V[b][r]: g2[iV(b, r)] = V[b][r]
    for c in range(nW):
        if W[c][r]: g1[iW(c, r)] = -W[c][r]; g2[iW(c, r)] = -W[c][r]
    gens += [g1, g2]
def unit(n, k): return [F(int(i == k)) for i in range(n)]
def cskew(M): return [M[i][j] for i, j in SKEW_PAIRS]
def csym(M): return [M[i][j] for i, j in SYM_PAIRS]
def transpose(M): return [list(x) for x in zip(*M)]
def add(A, B, s=1): return [[A[i][j] + s * B[i][j] for j in range(4)] for i in range(4)]
LUcols = [(skew_matrix(unit(6, k))) for k in range(6)]
LVcols = [(sym_matrix(unit(10, k))) for k in range(10)]
for i in range(4):
    for j in range(4):
        X = [[F(int(p == i and q == j)) for q in range(4)] for p in range(4)]
        XT = transpose(X)
        LU = [cskew(add(matmul(X, A), matmul(A, XT))) for A in LUcols]            # LU[k] = image of basis k
        LV = [csym(add([[-t for t in row] for row in matmul(XT, B)], matmul(B, X), -1)) for B in LVcols]
        # delta u = LU^T u : (delta u)_k = sum_m LU[k][m] u_m
        LW = []
        for k in range(16):
            E = [[F(int(4 * p + q == k)) for q in range(4)] for p in range(4)]
            LW.append([x for row in add(matmul(X, E), matmul(E, X), -1) for x in row])
        g = {}
        for r in range(R):
            for k in range(nU):
                s = sum(LU[k][m] * U[m][r] for m in range(nU))
                if s: g[iU(k, r)] = s
            for k in range(nV):
                s = sum(LV[k][m] * V[m][r] for m in range(nV))
                if s: g[iV(k, r)] = s
            for k in range(nW):      # delta w = -LW w with LW as matrix whose column k' = image of basis k'
                s = -sum(LW[m][k] * W[m][r] for m in range(nW))
                if s: g[iW(k, r)] = s
        gens.append(g)

bad = sum(1 for g in gens if any(sum(row.get(k, 0) * v for k, v in g.items()) for row in rows))
print(f"generators: {len(gens)} (48 per-term + 16 gl_4); generators with J g != 0 (exact): {bad}")
rg = rank_mod(gens); rj = rank_mod(rows)
print(f"[full, {NV} variables]")
print(f"  rank of generators mod p      : {rg}")
print(f"  rank of Jacobian mod p        : {rj}  -> dim ker J <= {NV - rj} over Q")
ok_full = (bad == 0 and rg == 63 and NV - rj == 63)

# ---- zero pattern frozen: variables = nonzero entries of the stored solution ----
nz = set()
for r in range(R):
    for a in range(nU):
        if U[a][r]: nz.add(iU(a, r))
    for b in range(nV):
        if V[b][r]: nz.add(iV(b, r))
    for c in range(nW):
        if W[c][r]: nz.add(iW(c, r))
rows_p = [{k: v for k, v in row.items() if k in nz} for row in rows]
rows_p = [r_ for r_ in rows_p if r_]
diag_gens = [gens[48 + 4 * s + s] for s in range(4)]          # X = E_ss  (torus directions)
pat_gens = gens[:48] + diag_gens
assert all(k in nz for g in pat_gens for k in g)               # these preserve the zero pattern
bad_p = sum(1 for g in pat_gens if any(sum(row.get(k, 0) * v for k, v in g.items()) for row in rows_p))
rgp = rank_mod(pat_gens); rjp = rank_mod(rows_p)
print(f"[zero pattern frozen, {len(nz)} variables]")
print(f"  generators (48 per-term + 4 torus) with J g != 0 (exact): {bad_p}")
print(f"  rank of generators mod p      : {rgp}")
print(f"  rank of Jacobian mod p        : {rjp}  -> dim ker J <= {len(nz) - rjp} over Q")
ok_pat = (bad_p == 0 and rgp == 51 and len(nz) - rjp == 51)

ok = ok_full and ok_pat
print("RESULT:", "dim ker J = 63 (all variables) and 51 (zero pattern frozen) = dim of the gauge orbits; "
      "locally rigid modulo GL_4 x per-term scalings" if ok else "MISMATCH")
sys.exit(0 if ok else 1)
