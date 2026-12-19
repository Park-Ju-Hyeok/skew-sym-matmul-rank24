#!/usr/bin/env python3
"""Multi-Koszul scan on the concise form T' in Q^6 x Q^10 x Q^15 (T lies in A⊗B⊗H, H = trace-free hyperplane of Q^16).
Dropping coordinate 15 is an isomorphism H -> Q^15, so R(T') = R(T). Only candidates with dimension ceiling > 18 can give >= 19."""
from itertools import combinations, product
from math import comb, ceil
import sys
from common import tensor  # requires common.py + multi_koszul_exact_scan.py + multi_koszul_18.py in same dir
sys.setrecursionlimit(10000)
import multi_koszul_exact_scan as M
from multi_koszul_18 import rank_mod
DIMS = (6, 10, 15)
M.DIMS = DIMS
T = [[[int(x) for x in row[:15]] for row in mat] for mat in tensor()]
# sanity: slice 15 = -(c0+c5+c10)
T16 = tensor()
assert all(T16[a][b][15] == -(T16[a][b][0]+T16[a][b][5]+T16[a][b][10]) for a in range(6) for b in range(10))
# generalise build_rows
from multi_koszul_exact_scan import factor_action, f
def build_rows(us):
    S=[list(combinations(range(n),abs(u))) for n,u in zip(DIMS,us)]
    Tg=[list(combinations(range(n),abs(u+1))) for n,u in zip(DIMS,us)]
    src=list(product(*S)); tidx={J:k for k,J in enumerate(product(*Tg))}
    nz=[(a,b,c,T[a][b][c]) for a in range(6) for b in range(10) for c in range(15) if T[a][b][c]]
    rows=[]
    for I in src:
        row={}
        for a,b,c,v in nz:
            out=[];s=1
            for n,u,x,Ii in zip(DIMS,us,(a,b,c),I):
                r=factor_action(n,u,x,Ii)
                if r is None: break
                out.append(r[0]); s*=r[1]
            else:
                k=tidx[tuple(out)]; row[k]=row.get(k,0)+v*s
        rows.append(row)
    return rows,len(tidx),len(src)
res=[]
for us in product(*(range(-n,n) for n in DIMS)):
    sd=td=mu=1
    for n,u in zip(DIMS,us):
        sd*=comb(n,abs(u)); td*=comb(n,abs(u+1)); mu*=comb(n-1,f(u))
    ceil_=min(sd,td)/mu
    if ceil_>17:
        rows,nc,nr=build_rows(us)
        rk=max(rank_mod(rows,q) for q in (2**31-1,1000003))
        res.append((ceil(rk/mu),rk,mu,us,nr,nc,ceil_))
res.sort(reverse=True)
print("candidates (ceiling>17):",len(res))
for r in res[:10]: print(r)
print("max ceiling:",max(r[-1] for r in res) if res else None)
print("any with bound>=19:",[r for r in res if r[0]>=19])
