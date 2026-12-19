import sys,time,json,numpy as np
from eq import *
def perm_mat(perm,signs=None):
    P=np.zeros((4,4))
    for i in range(4): P[perm[i],i]=1 if signs is None else signs[i]
    return P
CONFIGS={
 'Z2_diag1100': (np.diag([1.,1.,-1.,-1.]),2),
 'Z2_diag1110': (np.diag([1.,1.,1.,-1.]),2),
 'Z2_perm01_23':(perm_mat([1,0,3,2]),2),
 'Z2_perm01':   (perm_mat([1,0,2,3]),2),
 'Z3_perm012':  (perm_mat([1,2,0,3]),3),
 'Z4_perm0123': (perm_mat([1,2,3,0]),4),
 'Z4_signed':   (perm_mat([1,2,3,0],[1,1,1,-1]),4),
 'Z2_perm01_diag': (perm_mat([1,0,2,3],[1,1,1,-1]),2),
}
def pick_fixed(P,m,R,rng):
    Gu,Gv,Gw=action(P)
    ev=[1.0,-1.0] if m%2==0 else [1.0]
    for _ in range(200):
        f=int(rng.integers(0,9)) if m>1 else 0
        if (R-f)%m: continue
        k=(R-f)//m
        pats=[]
        for _ in range(f):
            while True:
                al,be=rng.choice(ev),rng.choice(ev)
                ga=al*be
                if ga in ev: break
            pats.append((al,be,ga))
        ok=True
        for (al,be,ga) in pats:
            if eigbasis(Gu,al).shape[1]==0 or eigbasis(Gv,be).shape[1]==0 or eigbasis(Gw,ga).shape[1]==0: ok=False
        if ok: return k,pats
    raise RuntimeError
if __name__=="__main__":
    name=sys.argv[1]; R=int(sys.argv[2]); budget=float(sys.argv[3]); TMAX=float(sys.argv[5]) if len(sys.argv)>5 else 45; seed0=int(sys.argv[4]) if len(sys.argv)>4 else 0
    P,m=CONFIGS[name]; t0=time.time(); best=(9,None); n=0; found=[]
    while time.time()-t0<budget:
        rng=np.random.default_rng(seed0+n); n+=1
        k,pats=pick_fixed(P,m,R,rng); L,RR=build(P,m,k,pats)
        p0=rng.standard_normal(L.shape[1])*0.5
        p,e,it=lmreg_g(p0,R,L,iters=6000,tmax=TMAX)
        mx=abs(L@p).max()
        if e<best[0]: best=(e,(k,len(pats),it,mx))
        if e<1e-9: found.append((seed0+n-1,e,mx)); np.save(f"hit_{name}_R{R}_s{seed0+n-1}.npy",L@p)
    print(f"{name} R={R}: starts={n} best_relerr={best[0]:.2e} (free={best[1][0]},fixed={best[1][1]},its={best[1][2]},maxabs={best[1][3]:.1f}) hits(<1e-9)={found}",flush=True)
