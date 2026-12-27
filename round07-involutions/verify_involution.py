# Independent arithmetic and finite checks for the involution restrictions.
from itertools import combinations
from math import comb
from pathlib import Path
import json
root=Path(__file__).parent
def read(name):return json.loads((root/name).read_text(encoding='utf-8-sig'))
sources=read('dual_source_bounds.json')+read('constituent_source_bounds.json')
table={(r['n'],r['k']):r['upper'] for r in sources}
assert all(table[38-t,20-t]<9 for t in (1,2,3))
def can(n,k,d):
    if k<=0:return True
    if k>n:return False
    if sum(-(-d//2**i) for i in range(k))>n:return False
    if 2**k*sum(comb(n,i) for i in range(min(n,(d-1)//2)+1))>2**n:return False
    return not any(nn==n and kk<=k and upper<d for (nn,kk),upper in table.items())
def packing(c,f,k):
    volume=sum(comb(c,a)*comb(f,b) for a in range(c+1) for b in range(f+1) if 2*a+b<=4)
    return k<=0 or 2**k*volume<=2**(c+f)
surv=[]
for c in range(1,20):
    f=38-2*c
    for r in range(1,10):
        k=19-r
        if not can(c,r,5):continue
        if not can(f,k-c,9) or not can(c,k-f,5):continue
        if not packing(c,f,k):continue
        # Additional shortening: at most one dimension per compressed coordinate.
        if any(not(can(c-j+f-h,k-j-h,5) and can(f-h,k-j-h-(c-j),9)
                   and can(c-j,k-j-h-(f-h),5) and packing(c-j,f-h,k-j-h))
               for j in range(c+1) for h in range(f+1)):continue
        surv.append([c,f,r,k])
assert surv==read('involution_bounds.json')['survivors']
print('PASS independent rank bounds:',len(surv),'survivors of 171')
# c=13: fixed-only line v of weight w; all unit cosets must have minwt>=7;
# two unit lifts need minwt>=5 in their sum coset.
counts13=[]
for w in range(9,13):
    v=(1<<w)-1
    dist=lambda x:min(x.bit_count(),(x^v).bit_count())
    high=[x for x in range(1<<12) if x<=(x^v) and dist(x)>=7]
    pairs=sum(dist(x^y)>=5 for x,y in combinations(high,2))
    assert pairs==0
    counts13.append([w,len(high),pairs])
print('PASS c13 quotient constraints',counts13)
# c=14 with fixed-only line: no triple of pairwise separated cosets.
counts14=[]
for w in (9,10):
    v=(1<<w)-1
    dist=lambda x:min(x.bit_count(),(x^v).bit_count())
    high=[x for x in range(1<<10) if x<=(x^v) and dist(x)>=5]
    triples=sum(dist(x^y)>=5 for x,y in combinations(high,2))
    assert triples==0
    counts14.append([w,len(high),triples])
print('PASS c14 nonzero kernel',counts14)
# c=14 with zero kernel: zero-type labels weight>=7, pair sums >=5,
# triple sums >=3. No legal triple; any legal pair has a weight-7 member.
H=[x for x in range(1<<10) if x.bit_count()>=7]
pairs=[(x,y) for x,y in combinations(H,2) if (x^y).bit_count()>=5]
assert pairs and all(min(x.bit_count(),y.bit_count())==7 for x,y in pairs)
assert not any((x^z).bit_count()>=5 and (y^z).bit_count()>=5 and (x^y^z).bit_count()>=3
               for x,y in pairs for z in H if z!=x and z!=y)
# Plotkin on parity-extended length 11: size <=12; equality forces every pair
# to have distance exactly 6 after extension, hence original distances 5,6.
assert 6*comb(13,2)>11*(13//2)*(13-13//2)
assert 6*comb(12,2)==11*36
a=(1<<7)-1;missing=((1<<10)-1)^a
assert all((a^d).bit_count()<3 for d in range(1<<10) if not d&missing and d.bit_count() in (5,6))
print('PASS c14 zero kernel: legal label pairs',len(pairs),'no legal triples; projection obstruction')
# c15 rank6: each nonzero parity type holds <=4 labels by parity extension
# to length 9, distance 6, and Plotkin. Zero type holds <=1.
assert 6*comb(5,2)>9*(5//2)*(5-5//2)
H8=[x for x in range(1<<8) if x.bit_count()>=7]
assert all((x^y).bit_count()<5 for x,y in combinations(H8,2))
assert 3*4+1<15
final=[p for p in surv if (p[0],p[2]) not in {(13,5),(14,6),(15,6)}]
assert len(final)==9 and min(p[0] for p in final)==15
print('PASS final:',final)
(root/'verified_involution.json').write_text(json.dumps(dict(initial_cases=171,arithmetic_survivors=surv,final_survivors=final,c13=counts13,c14_kernel=counts14,c14_zero_pairs=len(pairs)),indent=2))
