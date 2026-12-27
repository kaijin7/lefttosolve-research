from itertools import product, combinations
from functools import lru_cache
from math import comb
from pathlib import Path
import json
root=Path(__file__).parent
P3={10:(9,5),11:(7,6),12:(7,6)}
P2={15:(7,),16:(7,8),17:(7,8,9),18:(8,9),19:(9,)}
@lru_cache(None)
def masks(n,k):
    return tuple(sum(1<<i for i in p) for p in combinations(range(n),k))
@lru_cache(None)
def bound(q,weights,k,d):
    n=len(weights)
    if k<=0:return True
    if k>n:return False
    # weighted Singleton via puncturing a set of total weight below d
    if sum(sorted(weights)[:n-k+1])<d:return False
    r=(d-1)//2
    p=[1]+[0]*r
    for w in weights:
        for j in range(r,w-1,-1):p[j]+=(q-1)*p[j-w]
    if q**k*sum(p)>q**n:return False
    # Also ordinary Griesmer for d/max weight, if weights are nonempty.
    e=(d+max(weights)-1)//max(weights)
    if sum((e+q**j-1)//q**j for j in range(k))>n:return False
    return True
def shorten(q,groups,k,d):
    for removed in product(*(range(n+1) for w,n in groups)):
        if not bound(q,tuple(w for (w,n),r in zip(groups,removed) for _ in range(n-r)),k-sum(removed),d):return False
    return True
def subs(s):
    u=s
    while u:
        yield u;u=(u-1)&s
def dim2q(S,J,q):
    # Existence of a q-linear 2-space, tested by partition of active
    # coordinates into zero sets of its q+1 projective lines.
    if q==2:
        v=[s for s in subs(J) if s in S]
        return any((a^b) in S for i,a in enumerate(v) for b in v[:i])
    for A in subs(J):
        z={A^u for u in subs(A) if u in S}
        nonempty=z-{0}
        def dfs(rem,k):
            if rem==0:return k==0 or 0 in z
            if k==0:return False
            bit=rem&-rem
            return any(t&bit and (t&rem)==t and dfs(rem^t,k-1) for t in nonempty)
        if dfs(A,q+1):return True
    return False
def dimtest(S,n,k,q,strong=True):
    if k<=0:return True
    if k>n or len(S)<(q**k-1)//(q-1) and q==2:return False
    if not S:return False
    # For GF4 several projective words may have identical support,
    # hence no projective-count lower bound on |S|.
    j=n-k+1
    for J in masks(n,j):
        if not any(u in S for u in subs(J)):return False
    if strong and k>=2:
        for J in masks(n,j+1):
            if not dim2q(S,J,q):return False
    return True
def propagate(a,b,c,d,k,l,u,v):
    # order of compressed bits: paired triple, single triple,
    # paired original singleton, single original singleton.
    n=a+b+c+d; m=a+b
    W=[6]*a+[3]*b+[2]*c+[1]*d
    Q=[2]*a+[1]*b
    fw=[sum(w for j,w in enumerate(W) if s>>j&1) for s in range(1<<n)]
    qw=[sum(w for j,w in enumerate(Q) if t>>j&1) for t in range(1<<m)]
    F={s for s in range(1,1<<n) if fw[s]>=9}
    E={t for t in range(1,1<<m) if qw[t]>=5}
    # F-image has zero bits on all unpaired positions.
    fi_idx=list(range(a))+list(range(m,m+c))
    def expand(s):return sum(1<<j for i,j in enumerate(fi_idx) if s>>i&1)
    def compact(s):return sum(1<<i for i,j in enumerate(fi_idx) if s>>j&1)
    fimask=sum(1<<i for i in fi_idx); eimask=(1<<a)-1
    def compatible(s,t):return fw[s]+2*qw[t]-4*qw[s&t]>=9
    history=[]
    while True:
        old=(len(F),len(E)); history.append(old)
        def ftest(S):
            return dimtest(S,n,k-v,2) and dimtest({compact(s) for s in S if s&~fimask==0},a+c,v,2)
        def etest(S):
            return dimtest(S,m,l-u,4) and dimtest({t for t in S if t&~eimask==0},a,u,4)
        if not ftest(F):return dict(status='excluded',reason='F kernel/image shortening',history=history)
        if not etest(E):return dict(status='excluded',reason='E kernel/image shortening',history=history)
        F={s for s in F if etest({t for t in E if compatible(s,t)})}
        if not ftest(F):return dict(status='excluded',reason='F after mixed E constraints',history=history+[ (len(F),len(E)) ])
        E={t for t in E if ftest({s for s in F if compatible(s,t)})}
        if (len(F),len(E))==old:break
    return dict(status='survives',history=history,F=sorted(F),E=sorted(E))
out=[];raw=0
for a in range(1,7):
 for b in range(13):
  for c in range(20):
   d=38-6*a-3*b-2*c
   if d<0 or 2*a+b not in P3 or 3*a+c not in P2:continue
   k,l=P3[2*a+b]
   for u in range(min(l//2,max(0,a-2))+1):
    for v in range(min(k//2,a+c)+1):
     if 2*u+v not in P2[3*a+c]:continue
     raw+=1
     row=dict(a=a,b=b,c=c,d=d,k=k,l=l,u=u,v=v,r=2*u+v)
     reasons=[]
     if not shorten(4,[(1,a)],u,3):reasons.append('E image')
     if not shorten(4,[(2,a),(1,b)],l-u,5):reasons.append('E kernel')
     if not shorten(2,[(6,a),(2,c)],v,9):reasons.append('F image')
     if not shorten(2,[(6,a),(3,b),(2,c),(1,d)],k-v,9):reasons.append('F kernel')
     if k==9 and v<a-1:reasons.append('F hyperplane')
     if reasons:row.update(status='excluded',reason=', '.join(reasons),stage='bounds')
     else:row.update(propagate(a,b,c,d,k,l,u,v));row['stage']='supports'
     out.append(row)
     print({x:y for x,y in row.items() if x not in ('F','E')},flush=True)
     (root/'order6_results.json').write_text(json.dumps(dict(raw=raw,records=out),indent=2))
print('TOTAL',raw,'survivors',sum(r['status']=='survives' for r in out),flush=True)
