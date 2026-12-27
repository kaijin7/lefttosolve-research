# Independent direct generator enumeration, using only parity-column scaling.
# Verify orbit coverage and all 107 fixed-part representatives without relying
# on the previous shortening exclusions or the JS bitset search.
from itertools import combinations, permutations, product
from pathlib import Path
from time import monotonic
from collections import Counter
import json
root=Path(__file__).parent

def legal(S):
    return all((a^b).bit_count()>=3 for a,b in combinations(S,2))
Q=[(0,)+T for T in combinations(range(1,32),3) if legal((0,)+T)]
T=[T for T in combinations(range(32),3) if legal(T)]
assert len(Q)==15 and len(T)==480
assert all(a^b^c==0 for _,a,b,c in Q)
def perm(x,p):return sum(((x>>i)&1)<<p[i] for i in range(5))
def pm(S,p,t=0):return tuple(sorted(perm(x,p)^t for x in S))
P=list(permutations(range(5)));A=Q[0]
assert {pm(A,p) for p in P}==set(Q)
PA=[p for p in P if pm(A,p)==A]
# Generate representatives independently from raw sets; no input files.
unseen=set(product(Q,T));D={'records':[]};covered=0
while unseen:
    b,c=min(unseen);orbit=set()
    for p in PA:
        B=pm(b,p)
        orbit.update((B,pm(c,p,u^v)) for u,v in product(A,B))
    assert orbit<=unseen
    unseen.difference_update(orbit);covered+=len(orbit)
    D['records'].append(dict(A=list(A),B=list(b),C=list(c)))
assert covered==7200 and len(D['records'])==107
print('PASS generated orbit coverage',covered,len(D['records']),flush=True)
W=[m.bit_count() for m in range(2048)]
FM=[s for s in range(1,2048) if (s&15).bit_count()%2==((s>>4)&15).bit_count()%2==(s>>8).bit_count()%2]
assert len(FM)==511
U=[u for u in range(1,2048) if W[u]>=5]
bad={}
for s in FM:
    for t in range(6):
        z=0
        for i,u in enumerate(U):
            if 3*W[s]+t+2*W[u]-4*W[s&u]<9:z|=1<<i
        bad[s,t]=z
def supports(rec):
    labels=rec['A']+rec['B']+rec['C'];badmask=0
    for s in FM:
        v=0
        for i,x in enumerate(labels):
            if s>>i&1:v^=x
        t=v.bit_count()
        assert 3*W[s]+t>=9
        badmask|=bad[s,t]
    return {u for i,u in enumerate(U) if not badmask>>i&1}
def sub(P):
    v=P
    while True:
        yield v
        if not v:break
        v=(v-1)&P
six=[m for m in range(2048) if W[m]==6]
def choose(S):
    opts=[]
    for P in six:
        ss=list(sub(P))
        if any(x in S for x in ss):continue
        I=2047^P
        rs=[sum(3**W[x] for x in ss if x|(1<<j) in S) for j in range(11) if I>>j&1]
        opts.append((sum(rs),P,rs))
    return min(opts) if opts else None
# independent GF4 scalar action in polynomial basis with x^2+x+1=0.
def scale2(v):
    z=0
    for i in range(6):
        a=(v>>(2*i))&3
        a=(a<<1)^(7 if a&2 else 0)
        z|=a<<(2*i)
    return z
M=[scale2(v) for v in range(4096)]
sp=[sum(1<<i for i in range(6) if (v>>(2*i))&3) for v in range(4096)]
def solve(S,P,deadline):
    assert not any(v in S for v in sub(P))
    I=2047^P
    ic=[i for i in range(11) if I>>i&1];pc=[i for i in range(11) if P>>i&1]
    pmask=[sum(1<<x for i,x in enumerate(pc) if v>>i&1) for v in range(64)]
    imask=[sum(1<<x for i,x in enumerate(ic) if v>>i&1) for v in range(32)]
    ok=[{v for v in range(64) if u|pmask[v] in S} for u in imask]
    rows=[[x for x in range(4096) if sp[x] in ok[1<<k]] for k in range(5)]
    order=sorted(range(5),key=lambda k:len(rows[k]))
    # For each used parity-column mask, normalize first nonzero in fresh columns
    # to 1. No restriction on row scalars or previously active column values.
    C={}
    for k in range(5):
        for used in range(64):
            C[k,used]=[x for x in rows[k] if all((used>>i)&1 or ((x>>(2*i))&3)<=1 for i in range(6))]
    nodes=[0]*6;tries=[0]*5;chosen=[];unknown=False
    def dfs(depth,span,used):
        nonlocal unknown
        nodes[depth]+=1
        if depth==5:return True
        if nodes[depth]%128==1 and monotonic()>deadline:
            unknown=True;return False
        k=order[depth];b=1<<k
        for x in C[k,used]:
            tries[depth]+=1
            # Test EVERY nonzero scalar of new row, not just projective normalization.
            multiples=(x,M[x],x^M[x])
            if any(sp[z^a] not in ok[m|b] for z,m in span for a in multiples):continue
            chosen.append((k,x))
            new=span+[(z^a,m|b) for z,m in span for a in multiples]
            if dfs(depth+1,new,used|sp[x]):return True
            chosen.pop()
            if unknown:return False
        return False
    found=dfs(0,[(0,0)],0)
    return dict(status='possible' if found else 'unknown' if unknown else 'excluded',P=P,I=I,ic=ic,pc=pc,row_counts=list(map(len,rows)),nodes=nodes,tries=tries,witness=chosen if found else None)
out=[];counts=Counter();start=monotonic()
for index,rec in enumerate(D['records']):
    S=supports(rec)
    p=choose(S)
    ans=solve(S,p[1],monotonic()+5) if p else dict(status='no_forced_basis')
    ans.update(index=index,A=rec['A'],B=rec['B'],C=rec['C'])
    out.append(ans);counts[ans['status']]+=1
    if ans['status']!='excluded' or rec.get('survives'):
        print('CASE',index,ans,flush=True)
    if index%10==9:print('PROGRESS',index+1,dict(counts),flush=True)
    (root/'standalone_results.json').write_text(json.dumps(dict(counts=counts,records=out,elapsed=monotonic()-start),indent=2))
print('DONE',dict(counts),'elapsed',monotonic()-start,flush=True)
assert counts=={'excluded':107}
