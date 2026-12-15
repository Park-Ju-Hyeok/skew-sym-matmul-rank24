import pickle,sys
from lm2 import *
from fractions import Fraction
x=np.load(sys.argv[1]); 
z=abs(x)<2e-4; y=x.copy(); y[z]=0; free=~z
y,e=refit(y,free,iters=200,tol=1e-14); print('zeros',z.sum(),'refit err',e)
if e<1e-10:
    idx=np.where(free)[0]; J=jac(y,R)[:,idx]; s=np.linalg.svd(J,compute_uv=False)
    print('free',len(idx),'nullity',np.sum(s<1e-7*s[0])+max(0,len(idx)-len(s)))
    v=np.sort(abs(y[idx])); print(np.round(v[::25],3))
    pickle.dump((y,free),open('sparse.pkl','wb'))
