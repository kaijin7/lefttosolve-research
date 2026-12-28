"""Enumerate normalized R=F2[t]/t^4 submodules of R^4 of required Jordan type."""
from itertools import product
from pathlib import Path
import json
root=Path(__file__).parent
T=[1,3,5,15] # t^j=(1+x)^j in the physical x basis
def phys(v):
    z=0
    for i in range(4):
        if v>>i&1:z^=T[i]
    return z
W=[sum(phys(x>>(4*j)&15).bit_count() for j in range(4)) for x in range(65536)]
def shift(x):return (x<<1)&0xeeee
def rowchoices(a,j):
    v=a[j]
    for R in product(*(range(0,1<<(a[k] if k<len(a) else 4),1<<v) for k in range(j+1,4))):
        yield (1<<(4*j+v))^sum(x<<(4*k) for k,x in enumerate(R,j+1))
def run(lengths):
    a=[4-s for s in lengths]
    opts=[list(rowchoices(a,j)) for j in range(len(a))]
    count=0;surv=[];hist={}
    # Recursive bottom-up distance pruning. Every generated submodule
    # has a triangular pivot system; no coefficient relation is lost.
    def dfs(j,S,R):
        nonlocal count
        if j<0:
            count+=1;surv.append(R[::-1]);return
        for r in opts[j]:
            B=[0];x=r
            for i in range(lengths[j]):
                B += [v^x for v in B];x=shift(x)
            assert x==0
            low=16
            for b in B[1:]:
                low=min(low,min(W[b^s] for s in S))
                if low<5:break
            key=str(j)+':'+str(low);hist[key]=hist.get(key,0)+1
            if low<5:continue
            dfs(j-1,[s^b for s in S for b in B],R+[r])
    dfs(len(a)-1,[0],[])
    raw=1
    for O in opts:raw*=len(O)
    print(lengths,'raw',raw,'survivors',count,'nodes',sum(hist.values()),flush=True)
    return dict(lengths=lengths,raw=raw,options=list(map(len,opts)),survivors=surv,hist=hist)
R=[run(s) for s in ([4,4],[4,3],[4,2,1],[3,3,1],[3,2,2])]
(root/'image8_results.json').write_text(json.dumps(R,separators=(',',':')))
