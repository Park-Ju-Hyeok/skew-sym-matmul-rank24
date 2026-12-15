import pickle,mpmath as mp,numpy as np
from collections import deque
R=24
X=[mp.mpf(s) for s in pickle.load(open('left4.pkl','rb'))]
y,fr2,form=pickle.load(open('exact_test.pkl','rb'))
def kind(i):
    if abs(X[i])<mp.mpf(10)**-30: return None
    return 1 if (i not in form or form[i][0]=='s6') else 0
def check(base,n,name):
    # nodes: rows 0..n-1, terms n..n+R-1 ; edge weight K
    adj={k:[] for k in range(n+R)}
    for a in range(n):
        for r in range(R):
            k=kind(base+a*R+r)
            if k is not None: adj[a].append((n+r,k)); adj[n+r].append((a,k))
    val={}; ok=True
    for s in range(n+R):
        if s in val or not adj[s]: continue
        val[s]=0; dq=deque([s])
        while dq:
            u=dq.popleft()
            for v,k in adj[u]:
                if v not in val: val[v]=val[u]^k; dq.append(v)
                elif val[v]!=val[u]^k: ok=False
    print(name,'consistent grading:',ok)
    return ok,val
oku,vu=check(0,6,'U'); okv,vv=check(6*R,10,'V'); okw,vw=check(16*R,16,'W')
if oku and okv and okw:
    p=[vu.get(a,0) for a in range(6)]; s=[vu.get(6+r,0) for r in range(R)]
    q=[vv.get(b,0) for b in range(10)]; t=[vv.get(10+r,0) for r in range(R)]
    w=[vw.get(c,0) for c in range(16)]; z=[vw.get(16+r,0) for r in range(R)]
    print('row parities p',p,'\n q',q,'\n w',w)
    print('term parity sums s+t+z (mod 2):',[(s[r]+t[r]+z[r])%2 for r in range(R)])
    bad=[(a,b,c) for a in range(6) for b in range(10) for c in range(16) if abs(__import__('core').T[a,b,c])>0 and (p[a]+q[b]+w[c])%2]
    print('nonzero T entries with odd row-parity sum:',len(bad))
    pickle.dump((p,q,w,s,t,z),open('grading.pkl','wb'))
