import numpy as np, itertools
from scipy.optimize import least_squares
# bases
skew=[]; 
for i,j in itertools.combinations(range(4),2):
    M=np.zeros((4,4)); M[i,j]=1; M[j,i]=-1; skew.append(M)
sym=[]
for i in range(4):
    for j in range(i,4):
        M=np.zeros((4,4)); M[i,j]=1; M[j,i]=1; sym.append(M)
# T[a,b,c] = (A_a B_b)[c] flattened 16 (c = i*4+j)
T=np.zeros((6,10,16))
for a,A in enumerate(skew):
    for b,B in enumerate(sym):
        T[a,b]=(A@B).reshape(16)
def unpack(x,R):
    U=x[:6*R].reshape(6,R); V=x[6*R:16*R].reshape(10,R); W=x[16*R:].reshape(16,R)
    return U,V,W
def recon(U,V,W): return np.einsum('ar,br,cr->abc',U,V,W)
def res(x,R):
    U,V,W=unpack(x,R); return (recon(U,V,W)-T).ravel()
def jac(x,R):
    U,V,W=unpack(x,R)
    n=len(x); J=np.zeros((6*10*16,n))
    E=np.eye
    # d/dU[a',r]: delta_{a a'} V[b,r] W[c,r]
    JU=np.einsum('ax,br,cr->abcxr',np.eye(6),V,W).reshape(960,6*R)
    JV=np.einsum('ar,bx,cr->abcxr',U,np.eye(10),W).reshape(960,10*R)
    JW=np.einsum('ar,br,cx->abcxr',U,V,np.eye(16)).reshape(960,16*R)
    return np.hstack([JU,JV,JW])
def solve(R,seed,reg=0.0,maxit=400):
    rng=np.random.default_rng(seed)
    x0=rng.standard_normal(32*R)*0.5
    f=lambda x: np.concatenate([res(x,R),reg*x]) if reg else res(x,R)
    g=(lambda x: np.vstack([jac(x,R),reg*np.eye(len(x))])) if reg else (lambda x: jac(x,R))
    s=least_squares(f,x0,jac=g,method='lm',max_nfev=maxit*10)
    return s.x, np.linalg.norm(res(s.x,R))/np.linalg.norm(T)
if __name__=="__main__":
    print(np.linalg.matrix_rank(T.reshape(6,-1)),np.linalg.matrix_rank(T.reshape(10,-1)),np.linalg.matrix_rank(T.reshape(16,-1)))
