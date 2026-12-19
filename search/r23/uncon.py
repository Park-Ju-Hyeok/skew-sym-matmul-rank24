import sys,time,numpy as np
from eq import *
R=int(sys.argv[1]); N=int(sys.argv[2]); s0=int(sys.argv[3]); tmax=float(sys.argv[4]); sc=float(sys.argv[5]) if len(sys.argv)>5 else 0.5
L=np.eye(32*R); st=gather_struct(L)
for s in range(s0,s0+N):
    rng=np.random.default_rng(s); p0=rng.standard_normal(32*R)*sc
    t=time.time(); p,e,it=lmreg_g(p0,R,L,iters=20000,tmax=tmax,struct=st)
    print(f"R={R} seed={s} relerr={e:.2e} its={it} maxabs={abs(p).max():.1f} t={time.time()-t:.0f}s",flush=True)
    if e<1e-9: np.save(f"unc_hit_R{R}_s{s}.npy",p)
