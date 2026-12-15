import pickle,mpmath as mp
from lm2 import *
mp.mp.dps=70
y,fr2,form=pickle.load(open('exact_test.pkl','rb'))
y2,e=refit(y,fr2,iters=100,tol=1e-15)
idx=np.where(fr2)[0]; print('leftover idx',idx,[('U','V','W')[0 if i<6*R else 1 if i<16*R else 2] for i in idx])
s6=mp.sqrt(6)
X=[mp.mpf(0)]*(32*R)
for i in range(32*R):
    if i in form:
        kd,p,q=form[i]; X[i]=mp.mpf(p)/q*(s6 if kd=='s6' else 1)
    elif fr2[i]: X[i]=mp.mpf(float(y2[i]))
    else: X[i]=mp.mpf(0)
Tm=[[[mp.mpf(float(T[a,b,c])) for c in range(16)] for b in range(10)] for a in range(6)]
def resid(X):
    U=[[X[a*R+r] for r in range(R)] for a in range(6)]; V=[[X[6*R+b*R+r] for r in range(R)] for b in range(10)]; W=[[X[16*R+c*R+r] for r in range(R)] for c in range(16)]
    out=[]
    for a in range(6):
        for b in range(10):
            pr=[U[a][r]*V[b][r] for r in range(R)]
            for c in range(16): out.append(mp.fsum(pr[r]*W[c][r] for r in range(R))-Tm[a][b][c])
    return out
for it in range(8):
    r=resid(X); nr=max(abs(v) for v in r); print(it,mp.nstr(nr,5),flush=True)
    if nr<mp.mpf(10)**-60: break
    s=mp.mpf(10)**int(-mp.floor(mp.log10(nr)))
    rf=np.array([float(v*s) for v in r]); xf=np.array([float(v) for v in X])
    J=jac(xf,R)[:,idx]; dx=np.linalg.lstsq(J,-rf,rcond=None)[0]
    for k,i in enumerate(idx): X[i]+=mp.mpf(float(dx[k]))/s
for i in idx:
    v=X[i]; print(i,mp.nstr(v,40))
    print('  pslq Q:',mp.pslq([v,1],maxcoeff=10**6,maxsteps=10**5,tol=mp.mpf(10)**-45),' Q(s6):',mp.pslq([v,1,s6],maxcoeff=10**6,maxsteps=10**5,tol=mp.mpf(10)**-45))
    print('  quad over Q(s6)?:',mp.pslq([v*v,v,v*s6,1,s6],maxcoeff=10**5,maxsteps=10**5,tol=mp.mpf(10)**-45))
    print('  findpoly:',mp.findpoly(v,4,maxcoeff=10**5,tol=mp.mpf(10)**-45))
pickle.dump([mp.nstr(v,70) for v in X],open('left4.pkl','wb'))
