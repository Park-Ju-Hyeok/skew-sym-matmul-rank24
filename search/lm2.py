import numpy as np
from core import *
R=24
def refit(x,free,iters=40,tol=1e-13):
    idx=np.where(free)[0]; y=x.copy(); lam=1e-3
    nT=np.linalg.norm(T)
    r=res(y,R); c=r@r
    for it in range(iters):
        J=jac(y,R)[:,idx]; g=J.T@r; H=J.T@J
        ok=False
        for _ in range(12):
            try:
                dx=np.linalg.solve(H+lam*np.eye(len(idx)),-g)
            except np.linalg.LinAlgError:
                lam*=10; continue
            y2=y.copy(); y2[idx]+=dx; r2=res(y2,R); c2=r2@r2
            if c2<c: y,r,c=y2,r2,c2; lam=max(lam/5,1e-12); ok=True; break
            lam*=5
        if not ok or np.sqrt(c)/nT<tol: break
    return y,np.sqrt(c)/nT
