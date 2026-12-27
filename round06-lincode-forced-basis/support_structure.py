from itertools import combinations,permutations
from pathlib import Path
import json
root=Path(__file__).parent
FMs=[s for s in range(1,2048) if (s&15).bit_count()%2==((s>>4)&15).bit_count()%2==(s>>8).bit_count()%2]
assert len(FMs)==511
def allowed(labels):
    F=[]
    for s in FMs:
        z=0
        for i in range(11):
            if s>>i&1:z^=labels[i]
        F.append((s,3*s.bit_count()+z.bit_count()))
    return {u for u in range(1,2048) if u.bit_count()>=5 and all(b+2*u.bit_count()-4*(u&s).bit_count()>=9 for s,b in F)}
def sub(j):
    u=j
    while u:
        yield u
        u=(u-1)&j
A=[0,7,25,30];B=[0,11,22,29]
out=[]
for C in ([0,13,23],[0,13,26],[0,15,19],[0,19,28]):
    S=allowed(A+B+list(C))
    blocks=[]
    # Every P with no allowed support contained forces its complement
    # to be an information set (projection is injective).
    for P in range(2048):
        if P.bit_count()!=6 or any(u in S for u in sub(P)):continue
        I=2047^P
        opts=[sum((1<<i)|v in S for v in (0,*sub(P))) for i in range(11) if I>>i&1]
        # Number of single-row support possibilities, weighted by nonzero count.
        wopts=[sum(3**v.bit_count() for v in (0,*sub(P)) if ((1<<i)|v) in S) for i in range(11) if I>>i&1]
        blocks.append((sum(wopts),sum(opts),P,opts,wopts))
    blocks.sort()
    print('C',C,'allowed',len(S),'forced info sets',len(blocks),'best',blocks[:3],flush=True)
    out.append(dict(C=C,allowed=sorted(S),forced=[dict(P=P,I=2047^P,score=a,options=b,opts=o,weighted=w) for a,b,P,o,w in blocks]))
(root/'support_structure.json').write_text(json.dumps(out,indent=2))
