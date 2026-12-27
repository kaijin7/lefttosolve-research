from itertools import product
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import json
root=Path(__file__).parent
exec((root/'split_lp.py').read_text().split('cases=')[0])
def lp3(ns,pairs,target):
    rows=[p for p in product(*(range(n+1) for n in ns)) if any(p)]
    def coeff(p,a):
        v=1
        for n,k,x in zip(ns,p,a):v*=K(2,n,k,x)
        return v
    A=[[-coeff(p,a) for a in pairs] for p in rows]
    b=[coeff(p,(0,0,0)) for p in rows]
    c=[1]*len(pairs)
    if not pairs:return dict(upper='1',excluded=1<target,dual={})
    val,d,it=simplex(A,b,c)
    if val+1<target-1e-5:
        val,d,it=simplex(A,b,c,True)
        assert val+1<target
        return dict(upper=str(val+1),excluded=True,dual={str(p):str(y) for p,y in zip(rows,d) if y},iterations=it)
    return dict(approx=val+1,excluded=False,iterations=it)
res=[]
for case in json.loads((root/'split_lp_results.json').read_text()):
    c,f,kF,kE=[case[k] for k in ('c','f','kF','kE')]
    P=set(map(tuple,case['possible'])); out=[]
    for u in range(5,c+1):
        pairs=[(a,b,t) for a,b,t in product(range(u+1),range(c-u+1),range(f+1)) if (a+b,t) in P and 2*u-a+3*b+t>=9]
        ans=lp3((u,c-u,f),pairs,2**kF)
        out.append(dict(u=u,**ans))
        print('REVERSE',c,f,kF,kE,u,ans,flush=True)
    res.append(dict(c=c,f=f,kF=kF,kE=kE,bounds=out))
    (root/'reverse_lp_results.json').write_text(json.dumps(res,indent=2))
