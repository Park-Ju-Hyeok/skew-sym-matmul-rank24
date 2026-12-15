import pickle,json,itertools
from fractions import Fraction as F
from core import T
import numpy as np
R=24
exec(open('verify_exact.py').read().split("bad=0")[0])   # builds U,V,W (pairs), mul, add
def spow(k):   # sqrt6^k as pair
    n=abs(k); base=(F(6)**(n//2)); pr=(base,F(0)) if n%2==0 else (F(0),base)
    if k>=0: return pr
    # inverse: 1/(a+b s6); here pr is pure rational or pure s6 multiple
    a,b=pr
    return (1/a,F(0)) if b==0 else (F(0),1/(6*b))
pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
sym=[(i,j) for i in range(4) for j in range(i,4)]
def build(eps,sg):
    e=[sg[0]*(eps[i]+eps[j]) for i,j in pairs]
    f=[sg[1]*(eps[j]+eps[k]) for j,k in sym]
    g=[sg[2]*(eps[k]-eps[i]) for i in range(4) for k in range(4)]
    return e,f,g
def israt(x): return x[1]==0
def try_eps(eps,sg):
    e,f,g=build(eps,sg)
    U2=[[mul(U[a][r],spow(e[a])) for r in range(R)] for a in range(6)]
    V2=[[mul(V[b][r],spow(f[b])) for r in range(R)] for b in range(10)]
    W2=[[mul(W[c][r],spow(g[c])) for r in range(R)] for c in range(16)]
    Ur=[[None]*R for _ in range(6)];Vr=[[None]*R for _ in range(10)];Wr=[[None]*R for _ in range(16)]
    for r in range(R):
        cols=[[U2[a][r] for a in range(6)],[V2[b][r] for b in range(10)],[W2[c][r] for c in range(16)]]
        par=[]
        for col in cols:
            ra=any(x[0]!=0 for x in col); sa=any(x[1]!=0 for x in col)
            if ra and sa: return None
            par.append(1 if sa else 0)
        # divide odd columns by sqrt6; compensate with rational factor on W
        comp=F(1); newcols=[]
        for col,p in zip(cols,par):
            if p: col=[mul(x,(F(0),F(1,6))) for x in col]; comp*=1  # x/sqrt6 = x*sqrt6/6
            newcols.append(col)
        n_odd=sum(par)
        if n_odd%2: return None
        factor=F(6)**(n_odd//2)   # (sqrt6)^n_odd
        newcols[2]=[mul(x,(factor,F(0))) for x in newcols[2]]
        for a in range(6): Ur[a][r]=newcols[0][a][0]
        for b in range(10): Vr[b][r]=newcols[1][b][0]
        for c in range(16): Wr[c][r]=newcols[2][c][0]
        if any(x[1]!=0 for col in newcols for x in col): return None
    return Ur,Vr,Wr
def check(Ur,Vr,Wr):
    bad=0
    for a in range(6):
        for b in range(10):
            for c in range(16):
                s=sum(Ur[a][r]*Vr[b][r]*Wr[c][r] for r in range(R))
                if s!=int(round(T[a,b,c])): bad+=1
    return bad
found=None
for eps in itertools.product((0,1),repeat=4):
    for sg in itertools.product((1,-1),repeat=3):
        out=try_eps(eps,sg)
        if out is None: continue
        bad=check(*out)
        print('eps',eps,'signs',sg,'rational columns ok; mismatches',bad,flush=True)
        if bad==0: found=(eps,sg,out); break
    if found: break
if found:
    eps,sg,(Ur,Vr,Wr)=found
    dens=[v.denominator for M in (Ur,Vr,Wr) for row in M for v in row]
    print('FOUND rational decomposition. eps',eps,'max denominator',max(dens),'nonzeros',sum(1 for M in (Ur,Vr,Wr) for row in M for v in row if v!=0))
    json.dump({'rank':R,'U':[[str(v) for v in row] for row in Ur],'V':[[str(v) for v in row] for row in Vr],'W':[[str(v) for v in row] for row in Wr]},open('../data/skewsym_r24_rational.json','w'))
    pickle.dump(found,open('rational.pkl','wb'))
else: print('no rationalization with these gauges')
