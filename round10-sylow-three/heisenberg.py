"""Exhaustive compatibility test for the nonabelian exponent-three group of order 27."""
from itertools import product
from pathlib import Path
import json
root=Path(__file__).parent
def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1
        if a&4:a^=7
        b>>=1
    return r
M=[[mul(a,b) for b in range(4)] for a in range(4)]
p=[1,2,3]
def scale(v,a):return tuple(M[x][a] for x in v)
def add(v,w):return tuple(a^b for a,b in zip(v,w))
def support(v):return sum(1<<i for i,a in enumerate(v) if a)
def fourier(v):
    return tuple(M[1][v[0]]^M[p[-j%3]][v[1]]^M[p[-2*j%3]][v[2]] for j in range(3))
V=list(product(range(4),repeat=3))
Z=(0,0,0)
# The two X-stabilizer orbits are A1,A2; the two Y-stabilizer orbits B1,B2.
# In the common irreducible module A uses the standard basis, B the Fourier basis.
def make_supports(t):
    S=set();minimum=38
    for x,y in product(V,repeat=2):
        if x==Z and y==Z:continue
        blocks=(x,y,fourier(add(x,y)),fourier(add(x,scale(y,t))))
        u=sum(support(w)<<(3*j) for j,w in enumerate(blocks))
        S.add(u);minimum=min(minimum,2*u.bit_count())
    return S,minimum
def rot(x,j):return ((x<<j)|(x>>(3-j)))&7
def rep(s):return sum(7<<(3*i) for i in range(4) if s>>i&1)
def binary_span(rows):
    S=[0]
    for x in rows:S += [x^y for y in S]
    return S
def basis(S):
    rows=[];T={0}
    for x in S:
        if x not in T:
            rows.append(x);T |= {x^y for y in T}
    return rows
out=[]
for t in (2,3):
    U,minE=make_supports(t)
    assert minE>=10
    # F = F0 + E_X + E_Y, with E_X and E_Y a GF4 line on each pair
    # of equal orbit types. The support of a local nonzero symbol is one
    # of 011,110,101, paired with a relative cyclic shift.
    needs=[]
    for s in range(4096):
        n=3*s.bit_count()
        mn=min([n]+[n+2*u.bit_count()-4*(s&u).bit_count() for u in U])
        needs.append(max(0,9-mn))
    needs[0]=0
    cnt=dict(phases=0,pure_E0=0,optimistic=0,maps=0,valid=0)
    survivors=[]
    for rA,rB in product(range(3),repeat=2):
        cnt['phases']+=1
        A=[0]+[s|(rot(s,rA)<<3) for s in (3,5,6)]
        B=[0]+[(s<<6)|(rot(s,rB)<<9) for s in (3,5,6)]
        K=[a^b for a,b in product(A,B)]
        if any(needs[s] for s in K):continue
        cnt['pure_E0']+=1
        for h in range(1,16):
            G=[s for s in range(16) if not ((s&h).bit_count()&1)]
            D={s:max(needs[rep(s)^w] for w in K) for s in G}
            if max(D.values())>2:continue
            cnt['optimistic']+=1
            span=binary_span(basis(G))
            for a,b,c in product(range(4),repeat=3):
                cnt['maps']+=1
                vals=binary_span([a,b,c])
                if all(v.bit_count()>=D[s] for s,v in zip(span,vals)):
                    cnt['valid']+=1;survivors.append((rA,rB,h,a,b,c))
    out.append(dict(t=t,minimum_E=minE,supports=len(U),counts=cnt,survivors=survivors))
    print(out[-1],flush=True)
(root/'heisenberg_results.json').write_text(json.dumps(out,indent=2))
