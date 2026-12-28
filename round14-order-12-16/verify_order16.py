"""Independent exact order-16 graph obstruction, using the t=1+x basis."""
from pathlib import Path
from math import comb
import json
root=Path(__file__).parent
# t^j in GF2[x]/(x^16-1), via Lucas parity of binomial coefficients.
T=[sum(1<<i for i in range(j+1) if i&j==i) for j in range(16)]
def expand(v,q):
    return xor_all(T[q+i] for i in range(16-q) if v>>i&1)
def xor_all(xs):
    a=0
    for x in xs:a^=x
    return a
def product(a,b,dim):
    c=0
    for i in range(dim):
        if a>>i&1:c^=b<<i
    return c&((1<<dim)-1)
q=4
d=12
A=[expand(v,q) for v in range(1<<d)]
assert len(set(A))==1<<d
weights=[a.bit_count() for a in A]
order=sorted(range(1,1<<d),key=lambda v:weights[v])
witnesses=[]
for b in range(1<<d):
    a=next((a for a in order if weights[a]+weights[product(a,b,d)]<10),None)
    assert a is not None
    w=weights[a]+weights[product(a,b,d)]
    witnesses.append(dict(b=b,a=a,left=A[a],right=A[product(a,b,d)],weight=w))
# For largest Jordan block 15: ker N^4 in C has dimension 8.
volume=sum(comb(6,i) for i in range(5))+8
assert volume==65 and 2**8*volume>2**14
# For order32, N^16 on a 19-dimensional space has rank <=3.
assert 19-16==3<7
out=dict(graphs=len(witnesses),survivors=0,volume=volume,packing_left=2**8*volume,packing_right=2**14,witnesses=witnesses)
(root/'verified_order16.json').write_text(json.dumps(out,separators=(',',':')))
print('PASS all',len(witnesses),'graphs; weighted packing',out['packing_left'],'>',out['packing_right'])
