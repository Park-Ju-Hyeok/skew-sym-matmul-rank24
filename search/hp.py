import pickle,mpmath as mp
from lm2 import *
mp.mp.dps=80
x,fr=pickle.load(open('best_uv.pkl','rb'))
idx=np.where(fr)[0]
print('free',len(idx))
Tm=[[[mp.mpf(float(T[a,b,c])) for c in range(16)] for b in range(10)] for a in range(6)]
X=[mp.mpf(float(v)) for v in x]
def resid(X):
    U=[[X[a*R+r] for r in range(R)] for a in range(6)]
    V=[[X[6*R+b*R+r] for r in range(R)] for b in range(10)]
    W=[[X[16*R+c*R+r] for r in range(R)] for c in range(16)]
    out=[]
    for a in range(6):
        for b in range(10):
            pr=[U[a][r]*V[b][r] for r in range(R)]
            for c in range(16):
                out.append(mp.fsum(pr[r]*W[c][r] for r in range(R))-Tm[a][b][c])
    return out
for it in range(8):
    r=resid(X); nr=max(abs(v) for v in r)
    print(it,mp.nstr(nr,5),flush=True)
    if nr<mp.mpf(10)**(-70): break
    s=mp.mpf(10)**int(-mp.floor(mp.log10(nr)))
    rf=np.array([float(v*s) for v in r])
    xf=np.array([float(v) for v in X])
    J=jac(xf,R)[:,idx]
    dx=np.linalg.lstsq(J,-rf,rcond=None)[0]
    for k,i in enumerate(idx): X[i]+=mp.mpf(float(dx[k]))/s
pickle.dump([str(v) for v in X],open('hp.pkl','wb'))
