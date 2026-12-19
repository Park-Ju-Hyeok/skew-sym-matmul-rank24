import numpy as np, itertools, time, sys
import scipy.sparse as sp
from lm import skew,sym,T,nT,unpack,resid
sympairs=[(i,j) for i in range(4) for j in range(i,4)]
skp=list(itertools.combinations(range(4),2))
cs=lambda M: np.array([M[i,j] for i,j in skp]); cy=lambda M: np.array([M[i,j] for i,j in sympairs])
def action(P):
    """matrices acting on term vectors: u->Gu u, v->Gv v, w->Gw w  (automorphism P of T)"""
    Pi=np.linalg.inv(P)
    FA=np.array([cs(P@A@P.T) for A in skew]).T
    FB=np.array([cy(Pi.T@B@Pi) for B in sym]).T
    FC=np.array([(P@np.eye(16)[k].reshape(4,4)@Pi).reshape(16) for k in range(16)]).T
    return FA.T, FB.T, np.linalg.inv(FC)
def jacfast(x,R):
    U,V,W=unpack(x,R); J=np.zeros((6,10,16,32*R))
    VW=V[:,None,:]*W[None,:,:]      # (10,16,R)
    UW=U[:,None,:]*W[None,:,:]      # (6,16,R)
    UV=U[:,None,:]*V[None,:,:]      # (6,10,R)
    for a in range(6): J[a,:,:,a*R:(a+1)*R]=VW
    for b in range(10): J[:,b,:,6*R+b*R:6*R+(b+1)*R]=UW
    for c in range(16): J[:,:,c,16*R+c*R:16*R+(c+1)*R]=UV
    return J.reshape(960,32*R)
def eigbasis(M,lam):
    w,v=np.linalg.eig(M); 
    # real eigenspace via null space of (M-lam I)
    u,s,vt=np.linalg.svd(M-lam*np.eye(len(M))); return vt[s<1e-9].T if (s<1e-9).any() or len(s)>0 and False else vt[(np.r_[s,np.zeros(len(M)-len(s))])<1e-9].T
def build(P,m,nfree,fixed_pats,rng=None):
    """cyclic group <P> of order m. nfree free orbits, fixed terms with eigen-sign patterns.
    returns L (32R x nparam), R"""
    Gu,Gv,Gw=action(P)
    R=m*nfree+len(fixed_pats)
    cols=[]; blocks=[]   # we assemble L as dense (32R, np)
    nparams=32*nfree+sum(0 for _ in fixed_pats)
    # first collect eigenspace bases
    fx=[]
    for (al,be,ga) in fixed_pats:
        Eu=eigbasis(Gu,al); Ev=eigbasis(Gv,be); Ew=eigbasis(Gw,ga)
        fx.append((Eu,Ev,Ew))
    npar=32*nfree+sum(e[0].shape[1]+e[1].shape[1]+e[2].shape[1] for e in fx)
    L=np.zeros((32*R,npar))
    def put(r,Mu,Mv,Mw,off,du,dv,dw):
        # u rows: a*R+r ; v rows: 6R+b*R+r ; w rows: 16R+c*R+r
        for a in range(6): L[a*R+r,off:off+du]=Mu[a]
        for b in range(10): L[6*R+b*R+r,off+du:off+du+dv]=Mv[b]
        for c in range(16): L[16*R+c*R+r,off+du+dv:off+du+dv+dw]=Mw[c]
    r=0; off=0
    for o in range(nfree):
        Pu=np.eye(6);Pv=np.eye(10);Pw=np.eye(16)
        for k in range(m):
            put(r,Pu,Pv,Pw,off,6,10,16); r+=1
            Pu=Gu@Pu;Pv=Gv@Pv;Pw=Gw@Pw
        off+=32
    for (Eu,Ev,Ew) in fx:
        put(r,Eu,Ev,Ew,off,Eu.shape[1],Ev.shape[1],Ew.shape[1]); off+=Eu.shape[1]+Ev.shape[1]+Ew.shape[1]; r+=1
    return L,R
def lmeq(p,R,L,iters=800,tol=1e-13,tmax=1e9,stall=150):
    t0=time.time(); lam=1e-1; f=lambda p:L@p
    x=f(p); r=resid(x,R); c=r@r; hist=[c]
    for it in range(iters):
        J=jacfast(x,R)@L; g=J.T@r; H=J.T@J; ok=False
        for _ in range(20):
            try: dp=np.linalg.solve(H+lam*np.eye(len(p)),-g)
            except np.linalg.LinAlgError: lam*=10; continue
            p2=p+dp; x2=f(p2); r2=resid(x2,R); c2=r2@r2
            if c2<c: p,x,r,c=p2,x2,r2,c2; lam=max(lam/3,1e-15); ok=True; break
            lam*=4
        hist.append(c)
        if not ok or np.sqrt(c)/nT<tol or time.time()-t0>tmax: break
        if it>stall and np.sqrt(c)/nT>1e-5 and hist[-stall]/c<1.02: break
    return p,np.sqrt(c)/nT,it

def lmreg(p,R,L,iters=1500,mu0=3e-2,decay=0.985,mumin=1e-13,tol=1e-13,tmax=1e9):
    """LM on |res|^2+mu|p|^2 with mu decaying -> 0 (balances term norms, escapes swamps)."""
    t0=time.time(); lam=1e-1; mu=mu0; f=lambda p:L@p
    x=f(p); r=resid(x,R); 
    cost=lambda r,p,mu: r@r+mu*(p@p)
    c=cost(r,p,mu)
    for it in range(iters):
        J=jacfast(x,R)@L; g=J.T@r+mu*p; H=J.T@J+mu*np.eye(len(p)); ok=False
        for _ in range(20):
            try: dp=np.linalg.solve(H+lam*np.eye(len(p)),-g)
            except np.linalg.LinAlgError: lam*=10; continue
            p2=p+dp; x2=f(p2); r2=resid(x2,R); c2=cost(r2,p2,mu)
            if c2<c: p,x,r,c=p2,x2,r2,c2; lam=max(lam/3,1e-15); ok=True; break
            lam*=4
        if not ok: 
            mu*=decay; c=cost(r,p,mu); continue
        mu=max(mu*decay,mumin) if it>5 else mu; c=cost(r,p,mu)
        if np.sqrt(r@r)/nT<tol or time.time()-t0>tmax: break
    return p,np.sqrt(r@r)/nT,it

def lmreg_sp(p,R,L,iters=3000,mu0=3e-2,decay=0.99,mumin=1e-13,tol=1e-13,tmax=1e9):
    Ls=sp.csr_matrix(L); LsT=Ls.T.tocsr()
    t0=time.time(); lam=1e-1; mu=mu0
    x=Ls@p; r=resid(x,R); c=r@r+mu*(p@p); I=np.eye(len(p))
    for it in range(iters):
        J=(LsT@jacfast(x,R).T).T; g=J.T@r+mu*p; H=J.T@J+mu*I; ok=False
        for _ in range(20):
            try: dp=np.linalg.solve(H+lam*I,-g)
            except np.linalg.LinAlgError: lam*=10; continue
            p2=p+dp; x2=Ls@p2; r2=resid(x2,R); c2=r2@r2+mu*(p2@p2)
            if c2<c: p,x,r,c=p2,x2,r2,c2; lam=max(lam/3,1e-15); ok=True; break
            lam*=4
        if it>5: mu=max(mu*decay,mumin)
        c=r@r+mu*(p@p)
        if np.sqrt(r@r)/nT<tol or time.time()-t0>tmax: break
    return p,np.sqrt(r@r)/nT,it

def gather_struct(L):
    Lc=sp.csc_matrix(L); n=L.shape[1]; nn=np.diff(Lc.indptr); K=nn.max()
    idx=np.zeros((K,n),dtype=np.int64); co=np.zeros((K,n))
    for j in range(n):
        s,e=Lc.indptr[j],Lc.indptr[j+1]; idx[:e-s,j]=Lc.indices[s:e]; co[:e-s,j]=Lc.data[s:e]
    return idx,co,sp.csr_matrix(L)
def lmreg_g(p,R,L,iters=4000,mu0=3e-2,decay=0.99,mumin=1e-13,tol=1e-13,tmax=1e9,struct=None):
    idx,co,Ls=struct if struct is not None else gather_struct(L)
    t0=time.time(); lam=1e-1; mu=mu0; I=np.eye(len(p))
    x=Ls@p; r=resid(x,R); c=r@r+mu*(p@p)
    for it in range(iters):
        JfT=jacfastT(x,R)
        JT=sum(JfT[idx[k]]*co[k][:,None] for k in range(idx.shape[0]))   # (np,960)
        g=JT@r+mu*p; H=JT@JT.T+mu*I; ok=False
        for _ in range(20):
            try: dp=np.linalg.solve(H+lam*I,-g)
            except np.linalg.LinAlgError: lam*=10; continue
            p2=p+dp; x2=Ls@p2; r2=resid(x2,R); c2=r2@r2+mu*(p2@p2)
            if c2<c: p,x,r,c=p2,x2,r2,c2; lam=max(lam/3,1e-15); ok=True; break
            lam*=4
        if it>5: mu=max(mu*decay,mumin)
        c=r@r+mu*(p@p)
        if np.sqrt(r@r)/nT<tol or time.time()-t0>tmax: break
    return p,np.sqrt(r@r)/nT,it

def jacfastT(x,R):
    """Jacobian transposed, shape (32R, 960), built directly (no copy)."""
    U,V,W=unpack(x,R)
    JT=np.zeros((32*R,6,10,16))
    VW=(V.T[:,:,None]*W.T[:,None,:])     # (R,10,16)
    UW=(U.T[:,:,None]*W.T[:,None,:])     # (R,6,16)
    UV=(U.T[:,:,None]*V.T[:,None,:])     # (R,6,10)
    for a in range(6): JT[a*R:(a+1)*R,a,:,:]=VW
    for b in range(10): JT[6*R+b*R:6*R+(b+1)*R,:,b,:]=UW
    for c in range(16): JT[16*R+c*R:16*R+(c+1)*R,:,:,c]=UV
    return JT.reshape(32*R,960)
