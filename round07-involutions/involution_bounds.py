from pathlib import Path
from math import comb
import json
root=Path(__file__).parent
def read(p):return json.loads((root/p).read_text(encoding='utf-8-sig'))
src=read('constituent_source_bounds.json')
dual=read('dual_source_bounds.json')
assert all(next(v['upper'] for v in dual if v['t']==t)==8 for t in (1,2,3))
T={(v['n'],v['k']):v['upper'] for v in src+dual}
def C(n,k):return comb(n,k) if 0<=k<=n else 0
def ball(n,d):return sum(C(n,j) for j in range((d-1)//2+1))
def gr(k,d):return sum((d+(1<<j)-1)//(1<<j) for j in range(k))
def kmax(n,d,table=True):
    return max(k for k in range(n+1) if gr(k,d)<=n and (1<<k)*ball(n,d)<=1<<n
               and (not table or not any(nn==n and kk<=k and ub<d for (nn,kk),ub in T.items())))
def wball(c,f,d=9):
    r=(d-1)//2
    return sum(C(c,a)*C(f,b) for a in range(r//2+1) for b in range(r-2*a+1))
def wmax(c,f):
    n=c+f
    return min(kmax(n,5), c+kmax(f,9),f+kmax(c,5),
               max(k for k in range(n+1) if (1<<k)*wball(c,f)<=1<<n))
records=[];surv=[]
for c in range(1,20):
    f=38-2*c
    # No duplicate columns: all swapped pairs are active, so rank >=1.
    for r in range(1,10):
        k=19-r
        reasons=[]
        if r>kmax(c,5):reasons.append('image minimum distance 5')
        if k>c+f:reasons.append('fixed ambient dimension')
        if k>c+kmax(f,9):reasons.append('shorten moved pairs')
        if k>f+kmax(c,5):reasons.append('shorten fixed positions')
        if (1<<k)*wball(c,f)>1<<(c+f):reasons.append('weighted sphere packing')
        # Every shortening of fixed part on j pair coordinates and h singles.
        found=None
        for j in range(c+1):
            for h in range(f+1):
                if k-j-h>wmax(c-j,f-h):found=[j,h];break
            if found:break
        if found:reasons.append('shortened weighted bounds')
        rec=dict(c=c,f=f,r=r,kF=k,excluded=bool(reasons),reasons=reasons,shortening=found)
        records.append(rec)
        if not reasons:surv.append((c,f,r,k))
print('surviving',surv)
(root/'involution_bounds.json').write_text(json.dumps(dict(cases=len(records),survivors=surv,records=records),indent=2))
