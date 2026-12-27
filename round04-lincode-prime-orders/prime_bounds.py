from itertools import product
from math import ceil
from pathlib import Path
import json
root=Path(__file__).parent
def gr(k,d):
    return sum((d+(1<<i)-1)//(1<<i) for i in range(k))
def kmax(n,d):
    return max(k for k in range(n+1) if gr(k,d)<=n)
def order(p):
    e=1;x=2%p
    while x!=1:e+=1;x=x*2%p
    return e
def factors(p):
    e=order(p);r=(p-1)//e
    return e,r
def calc():
    keep=[];all_cases=0
    for p in (3,5,7,11,13,17,19,23,29,31,37):
        e,r=factors(p);cases=[]
        # Each nonzero local simple cyclic module has uniform average
        # weight p*2^(e-1)/(2^e-1), independent of which irreducible.
        t=(10*((1<<e)-1)+p*(1<<(e-1))-1)//(p*(1<<(e-1)))
        for c in range(1,38//p+1):
            f=38-p*c
            # Fixed code is length c+f with repeated p-fold cycle coordinates.
            # Shortening cycle coords gives [f,k_F-c,9].
            # Shortening fixed coords gives [c,k_F-f,ceil(9/p)].
            kFcap=min(c+f,c+kmax(f,9),f+kmax(c,(9+p-1)//p))
            for kE in range(0,20,e):
                all_cases+=1;kF=19-kE
                if kF>kFcap:continue
                if kE>r*e*max(0,c-t+1):continue
                if kE>kmax(p*c,10):continue
                # Any choice of shortened complete cycles lowers dim by <=p-1 each.
                if any(kE-(p-1)*j>kmax(p*(c-j),10) for j in range(c+1)):continue
                cases.append((c,f,kF,kE,t,r))
        print('prime',p,'degree',e,'survivors',cases,flush=True)
        keep.extend((p,)+v for v in cases)
    return keep,all_cases
keep,total=calc()
# Two binary cyclic simplex components of length 7.
def rot(x,i,n=7):return ((x<<i)|(x>>(n-i)))&((1<<n)-1)
A={0}|{rot(0b0001011 ^ 0b0010000,i) for i in range(7)}
# Instead find the two cyclic linear [7,3,4] components exactly.
sub=[]
for x in range(1,128):
    if x.bit_count()!=4:continue
    O={0}|{rot(x,i) for i in range(7)}
    if len(O)==8 and all(a^b in O for a in O for b in O):
        if O not in sub:sub.append(O)
assert len(sub)==2 and sub[0]&sub[1]=={0}
a=min(sub[0]-{0});b=min(sub[1]-{0})
W=[(a^rot(b,i)).bit_count() for i in range(7)]
assert sorted(W)==[2,2,2,4,4,4,6]
good=[]
for u,v in product(range(7),repeat=2):
    totals=[W[i]+W[(i+u)%7]+W[(i+v)%7] for i in range(7)]
    if min(totals)>=10:good.append((u,v,totals))
print('p7 cross weights',W,'admissible relative phases',good,flush=True)
(root/'prime_bounds.json').write_text(json.dumps({'survivors':keep,'cases':total,'p7_weight_table':W,'p7_good':good},indent=2))
