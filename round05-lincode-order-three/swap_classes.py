import json
from pathlib import Path
from itertools import permutations,product
root=Path(__file__).parent
R=json.loads((root/'shorten3_results.json').read_text())
L=[r for r in R['records'] if all(q['status']=='possible' for q in r['results'])]
P=list(permutations(range(5)))
def pm(x,p):return sum(((x>>i)&1)<<p[i] for i in range(5))
def transform(S,p,t=0):return tuple(sorted(pm(x,p)^t for x in S))
def orbit(r):
    A,B,C=(tuple(r['F'][k]) for k in ('A','B','C'))
    ans=set()
    for p in P:
        a,b=transform(A,p),transform(B,p)
        for u,v in product(a,b):
            c=transform(C,p,u^v)
            ans.add((a,b,c));ans.add((b,a,c))
    return ans
groups=[]
for r in L:
    o=orbit(r)
    key=tuple(tuple(r['F'][k]) for k in ('A','B','C'))
    for g in groups:
        if key in g['orbit']:g['indices'].append(r['index']);break
    else:groups.append({'indices':[r['index']],'orbit':o})
print('Surviving ordered representatives:',len(L),'including exchange of equal-size groups:',[g['indices'] for g in groups])
(root/'swap_classes.json').write_text(json.dumps([g['indices'] for g in groups]))
