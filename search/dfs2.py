import pickle,time
from lm2 import *
from fractions import Fraction
from scipy.linalg import qr
x0,fr0,_,_=pickle.load(open('state2.pkl','rb'))
t0=time.time()
UV=np.zeros(32*R,bool); UV[:16*R]=True
def nullsp(x,fr):
    idx=np.where(fr)[0]; J=jac(x,R)[:,idx]
    u,s,vt=np.linalg.svd(J,full_matrices=True); r=np.sum(s>1e-7*s[0]); return idx,vt[r:].T
def uvdev(x,D=60):
    m=abs(x[:16*R])>1e-9
    return max(abs(x[i]-float(Fraction(x[i]).limit_denominator(D))) for i in np.where(m)[0])
best=[9,None]
def rec(x,fr,depth):
    if time.time()-t0>240: return
    idx,N=nullsp(x,fr)
    if N.shape[1]==0:
        dv=uvdev(x); print('isolated; uv dev',dv,flush=True)
        if dv<best[0]: best[0]=dv; best[1]=(x.copy(),fr.copy())
        return
    # choose coordinate in U/V with largest null weight and nonzero value
    wgt=np.abs(N).sum(1); wgt[~UV[idx]]=0; wgt[abs(x[idx])<1e-9]=0
    order=np.argsort(-wgt)[:3]
    for o in order[:2]:
        c=idx[o]; v=x[c]
        cs=sorted({Fraction(p,q) for q in range(1,9) for p in range(int(v*q)-1,int(v*q)+2)},key=lambda f:abs(float(f)-v))[:3]
        for f in cs:
            y=x.copy(); y[c]=float(f); fr2=fr.copy(); fr2[c]=False
            y2,e=refit(y,fr2,iters=60,tol=1e-14)
            if e<1e-11: rec(y2,fr2,depth+1)
rec(x0,fr0,0)
print('best',best[0],time.time()-t0)
if best[1]: pickle.dump(best[1],open('best_uv.pkl','wb'))
