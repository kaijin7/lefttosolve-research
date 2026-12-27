# For the unique degree-4 even constituent of a 5-cycle, all weight-4
# symbols are one coset of the order-5 subgroup of GF(16)^*.
from itertools import product
from pathlib import Path
import json
root=Path(__file__).parent
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&16:a^=19
    return z
pow=[1]
for i in range(14):pow.append(mul(pow[-1],2))
assert len(set(pow))==15
color={v:i%3 for i,v in enumerate(pow)}
# Projective length L dim 2 MDS code: normalized columns
# (1,0),(0,1),(1,1),(1,x),(1,y),...
# Normalize via row operation and arbitrary column multipliers;
# keep the actual multipliers modulo the order-5 subgroup, since
# shifts within each physical block are isometries.
def verify(L):
    checks=survivors=0;examples=[]
    for slopes in __import__('itertools').permutations(range(2,16),L-3):
        cols=[(1,0),(0,1),(1,1)]+[(1,x) for x in slopes]
        lines=[]
        for a,b in cols:
            line=[mul(b,c)^mul(a,d) for c,d in cols]
            assert line.count(0)==1
            lines.append([None if not v else color[v] for v in line])
        for scales in product(range(3),repeat=L-1):
            cs=(0,)+scales;checks+=1
            # Only L=5 has support four and requires coverage of all 3.
            if all(len({(v+c)%3 for v,c in zip(line,cs) if v is not None})==3 for line in lines):
                survivors+=1
                if len(examples)<10:examples.append((slopes,cs))
    print(L,checks,survivors,examples)
    return dict(length=L,checks=checks,survivors=survivors,examples=examples)
r=verify(5)
(root/'p5_colors.json').write_text(json.dumps(r,indent=2))
