import pickle,json
from fractions import Fraction as F
from core import T
import numpy as np
R=24
y,fr2,form=pickle.load(open('exact_test.pkl','rb'))
left={263:(F(0),F(-49,192)),302:(F(0),F(7,144)),308:(F(0),F(-7,144)),697:(F(0),F(8,147))}
def ent(i):
    if i in left: return left[i]
    if i in form:
        kd,p,q=form[i]; return (F(p,q),F(0)) if kd=='Q' else (F(0),F(p,q))
    return (F(0),F(0))
E=[ent(i) for i in range(32*R)]
def mul(x,y): return (x[0]*y[0]+6*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def add(x,y): return (x[0]+y[0],x[1]+y[1])
U=[[E[a*R+r] for r in range(R)] for a in range(6)]
V=[[E[6*R+b*R+r] for r in range(R)] for b in range(10)]
W=[[E[16*R+c*R+r] for r in range(R)] for c in range(16)]
bad=0
for a in range(6):
    for b in range(10):
        pr=[mul(U[a][r],V[b][r]) for r in range(R)]
        for c in range(16):
            s=(F(0),F(0))
            for r in range(R): s=add(s,mul(pr[r],W[c][r]))
            t=(F(int(round(T[a,b,c]))),F(0))
            if s!=t: bad+=1
print('mismatching coefficients out of 960:',bad)
den=set(); 
for e in E:
    for v in e: den.add(v.denominator)
print('max denominator',max(den),'nonzero entries',sum(1 for e in E if e!=(0,0)))
json.dump({'R':R,'field':'Q(sqrt6): each entry is [a,b] meaning a+b*sqrt(6), as strings p/q',
 'U':[[[str(v) for v in U[a][r]] for r in range(R)] for a in range(6)],
 'V':[[[str(v) for v in V[b][r]] for r in range(R)] for b in range(10)],
 'W':[[[str(v) for v in W[c][r]] for r in range(R)] for c in range(16)]},open('../data/skewsym_r24_Qsqrt6.json','w'))
