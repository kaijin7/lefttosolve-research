from fractions import Fraction as F
from math import comb
from pathlib import Path
from itertools import product
import json
root=Path(__file__).parent
# All count profiles for 33 pairs under a weight-20 involution.
rank_candidates=[]
for a in range(21):
    for b in range(21):
        for c in range(21):
            d=33-a-b-c
            if not 0<=d<=20:continue
            # Four outside bit patterns 00,01,10,11.
            U=8*(a*b+a*c+b*d+c*d)+32*(a*d+b*c)
            if U<20*33*(33-20):continue
            rank_candidates.append((a,b,c,d))
            assert 16*a*d < 400*max(0,a+d-20) or 16*b*c < 400*max(0,b+c-20), (a,b,c,d)
print('weight20: all 33-pair profiles excluded; global-rank survivors:',len(rank_candidates),rank_candidates,flush=True)
# For weight 21, 33 pairs, same outside bit inner products at most 1, opposite <=3.
assert all(a*(a-1)+(33-a)*(32-a)+18*a*(33-a)<21*33*(33-21) for a in range(34))
# For weight 22, |inner product|<=2.
assert 4*33*32<22*33*(33-22)
print('weights21,22 excluded',flush=True)
# Weight 12 split-distance LP, exact rational simplex.
def K(n,k,x):
    return sum((-1)**t*comb(x,t)*comb(n-x,k-t)
               for t in range(max(0,k-(n-x)),min(x,k)+1))
w=12;n=22-w
pairs=[(i,j,1 if i*2==w else 2) for i in range(w//2+1) for j in range(n+1) if i+j>=10]
rows=[(p,q) for p in range(0,w+1,2) for q in range(n+1) if p or q]
A=[[-m*K(w,p,i)*K(n,q,j) for i,j,m in pairs] for p,q in rows]
b=[2*comb(w,p)*comb(n,q) for p,q in rows]
c=[m for i,j,m in pairs]
def simplex(A,b,c):
    m,n=len(b),len(c)
    T=[[F(x) for x in row]+[F(i==j) for j in range(m)]+[F(b[i])] for i,row in enumerate(A)]
    T.append([-F(x) for x in c]+[F(0)]*(m+1))
    basis=list(range(n,n+m))
    for it in range(10000):
        neg=[j for j,v in enumerate(T[-1][:-1]) if v<0]
        if not neg:
            sol=[F(0)]*(m+n)
            for i,k in enumerate(basis):sol[k]=T[i][-1]
            dual=T[-1][n:n+m]
            assert all(y>=0 for y in dual)
            assert all(sum(dual[i]*A[i][j] for i in range(m))>=c[j] for j in range(n))
            assert sum(y*v for y,v in zip(dual,b))==T[-1][-1]
            return T[-1][-1],sol[:n],dual,it
        j=min(neg,key=lambda j:(T[-1][j],j)) if it<1000 else min(neg)
        cand=[i for i in range(m) if T[i][j]>0]
        assert cand
        i=min(cand,key=lambda i:(T[i][-1]/T[i][j],basis[i]))
        z=T[i][j];T[i]=[v/z for v in T[i]]
        for h in range(m+1):
            if h!=i:
                p=T[h][j]
                if p:T[h]=[x-p*y for x,y in zip(T[h],T[i])]
        basis[i]=j
    raise ValueError('iteration cap')
opt,x,dual,it=simplex(A,b,c)
print('weight12 exact split LP:',str(opt+2),float(opt+2),'pivots',it,flush=True)
res={'rank_candidates':rank_candidates,'weight12_bound':str(opt+2),'pivots':it,'primal':{str(p):str(v) for p,v in zip(pairs,x) if v},'dual':{str(p):str(v) for p,v in zip(rows,dual) if v}}
(root/'translation_results.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res),flush=True)
