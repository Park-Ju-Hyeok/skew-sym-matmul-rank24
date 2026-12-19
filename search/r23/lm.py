import numpy as np, itertools, time
skew=[];sym=[]
for i,j in itertools.combinations(range(4),2):
    M=np.zeros((4,4));M[i,j]=1;M[j,i]=-1;skew.append(M)
for i in range(4):
    for j in range(i,4):
        M=np.zeros((4,4));M[i,j]=1;M[j,i]=1;sym.append(M)
T=np.zeros((6,10,16))
for a,A in enumerate(skew):
    for b,B in enumerate(sym): T[a,b]=(A@B).reshape(16)
nT=np.linalg.norm(T)
def unpack(x,R): return x[:6*R].reshape(6,R),x[6*R:16*R].reshape(10,R),x[16*R:].reshape(16,R)
def resid(x,R):
    U,V,W=unpack(x,R); return (np.einsum('ar,br,cr->abc',U,V,W)-T).ravel()
def jac(x,R):
    U,V,W=unpack(x,R)
    JU=np.einsum('ax,br,cr->abcxr',np.eye(6),V,W).reshape(960,6*R)
    JV=np.einsum('ar,bx,cr->abcxr',U,np.eye(10),W).reshape(960,10*R)
    JW=np.einsum('ar,br,cx->abcxr',U,V,np.eye(16)).reshape(960,16*R)
    return np.hstack([JU,JV,JW])
def lm(p0,R,L=None,iters=600,reg=1e-3,tol=1e-14,tmax=1e9):
    """minimise |res|^2; full x = L@p (L=None -> identity). returns p, relerr, iters"""
    t0=time.time()
    p=p0.copy(); lam=1e-1
    f=(lambda p:p) if L is None else (lambda p:L@p)
    x=f(p); r=resid(x,R); c=r@r
    for it in range(iters):
        J=jac(x,R); 
        if L is not None: J=J@L
        g=J.T@r; H=J.T@J
        ok=False
        for _ in range(20):
            try: dp=np.linalg.solve(H+lam*np.eye(len(p)),-g)
            except np.linalg.LinAlgError: lam*=10; continue
            p2=p+dp; x2=f(p2); r2=resid(x2,R); c2=r2@r2
            if c2<c: p,x,r,c=p2,x2,r2,c2; lam=max(lam/3,1e-15); ok=True; break
            lam*=4
        if not ok or np.sqrt(c)/nT<tol or time.time()-t0>tmax: break
    return p,np.sqrt(c)/nT,it
