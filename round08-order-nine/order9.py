"""Exact order-nine nontrivial-constituent constraints for [38,19,9]_2."""
from itertools import product
from pathlib import Path
import json
root=Path(__file__).parent
# F_64 = F_2[x]/(x^6+x^3+1), x has multiplicative order nine.
mod=0b1001001
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&64:a^=mod
    return z
def pow_(a,n):
    z=1
    while n:
        if n&1:z=mul(z,a)
        a=mul(a,a);n>>=1
    return z
assert all(pow_(a,63)==1 for a in range(1,64))
assert pow_(2,9)==1 and pow_(2,3)!=1
g=next(a for a in range(2,64) if pow_(a,63)==1 and all(pow_(a,63//p)!=1 for p in (3,7)))
powers=[pow_(g,j) for j in range(63)]
assert len(set(powers))==63
log={a:j for j,a in enumerate(powers)}
# cyclic embedding: basis x^i maps to x^i(1+x^3) in the binary length-nine cyclic ring.
def embed(a):return a^(a<<3)
def rot(a):return ((a<<1)&511)|(a>>8)
assert all(embed(mul(2,a))==rot(embed(a)) for a in range(64))
assert all(all(sum((embed(a)>>j)&1 for j in (i,i+3,i+6))%2==0 for i in range(3)) for a in range(64))
weight=[embed(pow_(g,j)).bit_count() for j in range(7)]
assert all(embed(a).bit_count()==weight[log[a]%7] for a in range(1,64))
# Each column is a projective point of P^1(F64); normalize by GL2 to
# (1,0),(0,1),(1,1),(1,t), t!=0,1.
# The remaining column scales modulo cyclic rotation belong to C7.
# Global scalar lets the first scale be one; 62*7^3 cases.
good=[]
cnt=[0]*5
hist={}
for t in range(2,64):
    cols=((1,0),(0,1),(1,1),(1,t))
    # one representative of each of 65 projective messages
    lines=[(0,1)]+[(1,a) for a in range(64)]
    msgs=[tuple(mul(u,a)^mul(v,b) for a,b in cols) for u,v in lines]
    for scales in product(range(7),repeat=3):
        e=(0,)+scales
        cnt[0]+=1
        # evaluate projective lines with one zero first
        phases=[[(-1 if not a else (log[a]+s)%7) for a,s in zip(m,e)] for m in msgs]
        mw=18
        for m in sorted(phases,key=lambda m:sum(a>=0 for a in m)):
            w=min(sum(weight[(a+h)%7] for a in m if a>=0) for h in range(7))
            mw=min(mw,w)
            if mw<10:break
        if mw>=10:good.append((t,e,mw))
        hist[mw]=hist.get(mw,0)+1
print('generator',g,'coset weights',weight,'cases',cnt[0],'survivors',len(good),'minimum histogram',hist)
print('first survivors',good[:10])
(root/'order9_results.json').write_text(json.dumps(dict(generator=g,weights=weight,cases=cnt[0],survivors=good,early_min_histogram=hist),indent=2))
