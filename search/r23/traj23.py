import sys,time,numpy as np
from eq import *
R=int(sys.argv[1]); s=int(sys.argv[2]); total=float(sys.argv[3]); sc=float(sys.argv[4]) if len(sys.argv)>4 else 0.5
L=np.eye(32*R); st=gather_struct(L)
rng=np.random.default_rng(s); p=rng.standard_normal(32*R)*sc
mu=3e-2; t0=time.time(); chunk=400
while time.time()-t0<total:
    p,e,it=lmreg_g(p,R,L,iters=chunk,mu0=mu,decay=0.995,tmax=1e9,struct=st)
    mu=max(mu*0.995**(it-5),1e-13)
    U,V,W=unpack(p,R)
    tn=np.sort(np.linalg.norm(U,axis=0)*np.linalg.norm(V,axis=0)*np.linalg.norm(W,axis=0))
    print(f"t={time.time()-t0:4.0f}s mu={mu:.1e} relerr={e:.2e} maxabs={abs(p).max():6.1f} max|term|={tn[-1]:8.1f} med={np.median(tn):6.2f}",flush=True)
    if e<1e-10: break
