import pickle,time
from lm2 import *
from fractions import Fraction
y,free=pickle.load(open('sparse.pkl','rb'))
U,V,W=[a.copy() for a in unpack(y,R)]
fr=free.copy()
for r in range(R):
    i=np.argmax(abs(U[:,r])); s=U[i,r]; U[:,r]/=s; W[:,r]*=s; fr[i*R+r]=False
    j=np.argmax(abs(V[:,r])); s=V[j,r]; V[:,r]/=s; W[:,r]*=s; fr[6*R+j*R+r]=False
x=np.concatenate([U.ravel(),V.ravel(),W.ravel()])
x,e=refit(x,fr,iters=50); print('norm err',e,'free',fr.sum())
idx=np.where(fr)[0]; s=np.linalg.svd(jac(x,R)[:,idx],compute_uv=False); print('nullity',np.sum(s<1e-7*s[0]))
nzU=(abs(U)>1e-9).sum(); print('nnz U,V,W',nzU,(abs(V)>1e-9).sum(),(abs(W)>1e-9).sum())
pickle.dump((x,fr,'n',1),open('state2.pkl','wb'))
# show distinct magnitudes in U,V
for nm,M in (('U',U),('V',V)):
    vals=sorted(set(np.round(abs(M[abs(M)>1e-9]),4))); print(nm,vals[:30])
