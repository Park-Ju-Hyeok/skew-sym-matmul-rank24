import sys,time,pickle
from core import *
R=24
seed=int(sys.argv[1]); TL=float(sys.argv[2]); t0=time.time()
nT=np.linalg.norm(T)
x=np.load('sol24_0.npy') if seed==0 else None
if x is None:
    for s in range(seed,seed+50):
        x,e=solve(R,s)
        if e<1e-12: print('found seed',s,flush=True); break
        if time.time()-t0>TL*0.5: sys.exit('no sol')
def lmstep(x,lam,eps,iters):
    mu=1e-3
    for _ in range(iters):
        w=lam/(x**2+eps)
        r=np.concatenate([res(x,R),np.sqrt(w)*x]); c=r@r
        J=np.vstack([jac(x,R),np.diag(np.sqrt(w))]); g=J.T@r; H=J.T@J
        for _ in range(10):
            dx=np.linalg.solve(H+mu*np.eye(len(x)),-g); y=x+dx
            wy=lam/(y**2+eps); ry=np.concatenate([res(y,R),np.sqrt(wy)*y])
            if ry@ry<c: x=y; mu=max(mu/5,1e-10); break
            mu*=5
    return x
lam,eps=1e-3,1e-1
while time.time()-t0<TL and eps>1e-9:
    x=lmstep(x,lam,eps,8)
    e=np.linalg.norm(res(x,R))/nT
    nz=np.sum(abs(x)>1e-4)
    print(f'eps {eps:.1e} lam {lam:.1e} err {e:.2e} nnz {nz}',round(time.time()-t0),flush=True)
    eps*=0.5
    if e>1e-3: lam*=0.5
np.save(f'irls_{seed}.npy',x)
