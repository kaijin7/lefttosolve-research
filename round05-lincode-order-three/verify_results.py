from pathlib import Path
from itertools import combinations,permutations,product
from math import comb
from fractions import Fraction
import json,ast
root=Path(__file__).parent
# Verify each claimed split-LP exclusion directly, without optimization.
def K(q,n,k,x):
    return sum((-1)**j*(q-1)**(k-j)*comb(x,j)*comb(n-x,k-j) for j in range(max(0,k-(n-x)),min(k,x)+1))
lp=json.loads((root/'split_lp_results.json').read_text())
num=0
for case in lp:
    c,f,kF,kE=(case[x] for x in ('c','f','kF','kE'))
    for ex in case['excluded']:
        s,t=ex['s'],ex['t']
        dual={ast.literal_eval(x):Fraction(y) for x,y in ex['dual'].items()}
        assert all(y>=0 for y in dual.values())
        for a,b in product(range(s+1),range(c-s+1)):
            if a+b<5 or 3*s+t-2*a+2*b<9:continue
            assert -sum(y*K(4,s,p,a)*K(4,c-s,r,b) for (p,r),y in dual.items())>=1
        ub=1+sum(y*K(4,s,p,0)*K(4,c-s,r,0) for (p,r),y in dual.items())
        assert ub==Fraction(ex['upper'])<4**kE
        num+=1
print('PASS exact rational dual certificates:',num)
# Orbit coverage independent of the JS representative ordering.
D=json.loads((root/'fixed_case_results.json').read_text())
def legal(xs):return all((a^b).bit_count()>=3 for a,b in combinations(xs,2))
Q=[(0,)+x for x in combinations(range(1,32),3) if legal((0,)+x)]
T=[x for x in combinations(range(32),3) if legal(x)]
assert len(Q)==15 and len(T)==480
assert all(a^b^c==0 for _,a,b,c in Q)
P=list(permutations(range(5)))
def pm(x,p):return sum(((x>>i)&1)<<p[i] for i in range(5))
def ps(S,p,t=0):return tuple(sorted(pm(x,p)^t for x in S))
A=Q[0];assert {ps(A,p) for p in P}==set(Q)
PA=[p for p in P if ps(A,p)==A]
covered=set()
for rec in D['records']:
    A0,B,C=(tuple(rec[k]) for k in ('A','B','C'))
    assert A0==A and B in Q and C in T
    orb=set()
    for p in PA:
        Bp=ps(B,p)
        for a,b in product(A,Bp):orb.add((Bp,ps(C,p,a^b)))
    assert not (covered&orb)
    covered|=orb
assert covered==set(product(Q,T))
print('PASS fixed-part orbit coverage:',len(covered),'raw cases,',len(D['records']),'normalized cases')
# Verify allowed supports and exact witnesses for the first 99 exclusions.
FM=[s for s in range(1,2048) if (s&15).bit_count()%2==((s>>4)&15).bit_count()%2==(s>>8).bit_count()%2]
assert len(FM)==511
E=[u for u in range(1,2048) if u.bit_count()>=5]
# Precompute one bitset per possible fixed word and its fixed-coordinate weight.
bad={}
for s in FM:
    for t in range(6):
        bits=0
        for i,u in enumerate(E):
            if 3*s.bit_count()+t+2*u.bit_count()-4*(s&u).bit_count()<9:bits|=1<<i
        bad[s,t]=bits
def get_allowed(rec):
    labels=rec['A']+rec['B']+rec['C']
    forbidden=0
    for s in FM:
        a=0
        for i in range(11):
            if (s>>i)&1:a^=labels[i]
        t=a.bit_count()
        assert 3*s.bit_count()+t>=9
        forbidden|=bad[s,t]
    return {u for i,u in enumerate(E) if not (forbidden>>i)&1}
def subs(j):
    while j:
        yield j
        j0=j
        # caller uses separate fixed ambient mask in below variant
        return
def allsubs(j):
    u=j
    while u:
        yield u
        u=(u-1)&j
def part_possible(s,allowed):
    # Each nonempty zero class of a projective line is allowed iff its
    # complementary support is allowed; disjoint zero classes partition s.
    zero={s^u for u in allsubs(s) if u in allowed}
    states={(0,0)}
    for z in sorted(zero-{0}):
        states|={(m|z,k+1) for m,k in list(states) if not m&z and k<5}
    return any(m==s and (k==5 or (k<5 and 0 in zero)) for m,k in states)
counts={'bad7':0,'fail8':0,'survives':0}
for rec in D['records']:
    allowed=get_allowed(rec)
    assert [sum(u.bit_count()==w for u in allowed) for w in range(12)]==rec['hist']
    if 'bad7' in rec:
        j=rec['bad7'];assert j.bit_count()==7
        assert not any(u in allowed for u in allsubs(j))
        counts['bad7']+=1
    elif 'fail8' in rec:
        j=rec['fail8'];assert j.bit_count()==8
        assert not any(part_possible(s,allowed) for s in allsubs(j) if s.bit_count()>=5)
        counts['fail8']+=1
    else:
        assert rec['survives']
        counts['survives']+=1
assert counts=={'bad7':68,'fail8':31,'survives':8}
print('PASS independent shortening witnesses:',counts)
(root/'verified_results.json').write_text(json.dumps({'LP_duals':num,'raw_fixed_cases':len(covered),'normalized_fixed_cases':len(D['records']),'verified_exclusions':counts},indent=2))
