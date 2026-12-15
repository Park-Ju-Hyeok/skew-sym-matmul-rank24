import pickle
from lm2 import *
x,fr=pickle.load(open('nice1.pkl','rb'))
s6=np.sqrt(6)
def nullity(x,fr):
    J=jac(x,R)[:,np.where(fr)[0]]; sv=np.linalg.svd(J,compute_uv=False); return int(np.sum(sv<1e-7*sv[0]))
def fixnear(x,fr,target,tol=3e-4):
    c=[i for i in np.where(fr)[0] if abs(abs(x[i])-target)<tol]
    for i in c[:4]:
        y=x.copy(); y[i]=np.sign(x[i])*target; f2=fr.copy(); f2[i]=False
        y2,e=refit(y,f2,iters=100,tol=1e-14)
        if e<1e-11: return y2,f2,i
    return None
for tgt in (1/6,4/21,1/3,2/3):
    print('nullity',nullity(x,fr))
    if nullity(x,fr)==0: break
    r=fixnear(x,fr,tgt)
    print('target',tgt,'ok' if r else 'fail')
    if r: x,fr,i=r; print('  fixed',i,'nullity now',nullity(x,fr))
print('final nullity',nullity(x,fr))
pickle.dump((x,fr),open('nice3.pkl','wb'))
def nearest(v,tol,qmax=96):
    for q in range(1,qmax+1):
        for base in (1.0,s6):
            p=round(v*q/base)
            if abs(v-p*base/q)<tol: return (q,base,p)
idx=np.where(fr)[0]; bad=[i for i in idx if abs(x[i])>1e-9 and not nearest(x[i],1e-9)]
print('free nonzero:',sum(1 for i in idx if abs(x[i])>1e-9),'not nice:',len(bad),[round(float(x[i]),6) for i in bad[:12]])
