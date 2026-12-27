from math import comb
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from pathlib import Path
import json
root=Path(__file__).parent
@lru_cache(None)
def K(q,n,k,x):
    return sum((-1)**i*(q-1)**(k-i)*comb(x,i)*comb(n-x,k-i)
               for i in range(max(0,k-(n-x)),min(k,x)+1))
def simplex(A,b,c,exact=False):
    m,n=len(b),len(c)
    cv=F if exact else float
    eps=0 if exact else 1e-8
    T=[[cv(x) for x in row]+[cv(i==j) for j in range(m)]+[cv(b[i])] for i,row in enumerate(A)]
    T.append([-cv(x) for x in c]+[cv(0)]*(m+1))
    basis=list(range(n,n+m))
    for it in range(10000):
        neg=[j for j,v in enumerate(T[-1][:-1]) if v<-eps]
        if not neg:
            dual=T[-1][n:n+m]
            if exact:
                assert all(y>=0 for y in dual)
                assert all(sum(y*row[j] for y,row in zip(dual,A))>=c[j] for j in range(n))
                assert sum(y*v for y,v in zip(dual,b))==T[-1][-1]
            return T[-1][-1],dual,it
        j=min(neg,key=lambda j:(T[-1][j],j)) if it<500 else min(neg)
        cand=[i for i in range(m) if T[i][j]>eps]
        if not cand:raise RuntimeError('unbounded')
        i=min(cand,key=lambda i:(T[i][-1]/T[i][j],basis[i]))
        d=T[i][j];T[i]=[v/d for v in T[i]]
        for h in range(m+1):
            if h==i:continue
            p=T[h][j]
            if abs(p)>eps:T[h]=[x-p*y for x,y in zip(T[h],T[i])]
        basis[i]=j
    raise RuntimeError('iteration cap')
def lp(q,n1,n2,pairs,target):
    rows=[(p,r) for p,r in product(range(n1+1),range(n2+1)) if p or r]
    A=[[-K(q,n1,p,a)*K(q,n2,r,b) for a,b in pairs] for p,r in rows]
    b=[K(q,n1,p,0)*K(q,n2,r,0) for p,r in rows]
    c=[1]*len(pairs)
    if not pairs:return dict(upper='1',excluded=1<target,dual={})
    val,d,it=simplex(A,b,c)
    # Round upward on dual coefficients, then validate; use exact simplex when needed.
    approx=val+1
    if approx<target-1e-5:
        val,d,it=simplex(A,b,c,True)
        assert val+1<target,(val,target)
        return dict(upper=str(val+1),excluded=True,dual={str(p):str(y) for p,y in zip(rows,d) if y},iterations=it)
    return dict(approx=approx,excluded=False,iterations=it)
cases=[(10,8,9,5),(11,5,9,5),(11,5,7,6),(12,2,7,6)]
results=[]
for c,f,kF,kE in cases:
    possible=[];exclusions=[];bounds=[]
    for s,t in product(range(c+1),range(f+1)):
        if 3*s+t<9:continue
        pairs=[(a,b) for a,b in product(range(s+1),range(c-s+1)) if a+b>=5 and 3*s+t-2*a+2*b>=9]
        res=lp(4,s,c-s,pairs,4**kE)
        if res['excluded']:exclusions.append(dict(s=s,t=t,**res));print('EXCLUDE',c,f,kF,kE,s,t,res['upper'],flush=True)
        else:possible.append((s,t))
        bounds.append((s,t,res.get('upper',res.get('approx'))))
    fixed=lp(2,c,f,possible,2**kF)
    rec=dict(c=c,f=f,kF=kF,kE=kE,excluded=exclusions,possible=possible,fixed=fixed,bounds=bounds)
    results.append(rec)
    print('CASE',c,f,kF,kE,'excluded',len(exclusions),'fixed',fixed,flush=True)
    (root/'split_lp_results.json').write_text(json.dumps(results,indent=2))
