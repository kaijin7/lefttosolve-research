# Standalone certificate checker, no LP solver and no imports from the generator.
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import comb
import ast,json
root=Path(__file__).parent
D=10**12
I=[(F(1),F(1)),(F(766044443118,D),F(766044443120,D)),(F(173648177666,D),F(173648177668,D)),(F(-1,2),F(-1,2)),(F(-939692620787,D),F(-939692620785,D))]
def cubic(x): return 8*x**3-6*x+1
for i in (1,2,4):
    lo,hi=I[i]
    assert cubic(lo)*cubic(hi)<0
assert -1<I[4][0]<I[4][1]<0<I[2][0]<I[2][1]<F(1,2)<I[1][0]<I[1][1]<1
def interval(k):
    k%=9
    return I[min(k,9-k)]
def canonical(x):
    return tuple(v%3 for v in x),sum(v//3 for v in x)%3
def neg(q):
    r,t=q
    return tuple((-v)%3 for v in r),(-t-sum(v!=0 for v in r))%3
def key(q):
    r,t=q
    u,v=neg(q)
    return min((tuple(sorted(r)),t),(tuple(sorted(u)),v))
basic=json.loads((root/'torsion_lp_results.json').read_text())
advanced=json.loads((root/'torsion_delsarte_results.json').read_text())
report=[]
for s in range(1,6):
    zero=((0,)*s,0)
    eps={canonical(e):e for e in product((-1,0,1),repeat=s)}
    assert len(eps)==3**s
    Q=[(r,t) for r in product(range(3),repeat=s) for t in range(3)]
    assert len(Q)==3**(s+1)
    rec=basic[s-1] if s<5 else advanced
    coeff={ast.literal_eval(k):F(v) for k,v in rec['f'].items()}
    def f(q):
        if q==zero:return F(1)
        if s==5:return coeff[key(q)]
        if q not in eps:return F(0)
        e=eps[q]
        return coeff[tuple(sorted((e.count(1),e.count(-1))))]
    values={q:f(q) for q in Q}
    assert all(values[q]==values[neg(q)] for q in Q)
    assert all(values[q]<=0 for q in Q if q not in eps)
    S=sum(values.values())
    assert S>0
    minlo=None; nc=0
    for k in product(range(9),repeat=s):
        if any((x-k[0])%3 for x in k):continue
        nc+=1;lo=F(0)
        for (r,t),v in values.items():
            a,b=interval(sum(x*y for x,y in zip(k,r))+3*k[0]*t)
            lo+=v*(a if v>=0 else b)
        assert lo>=0,(s,k,lo)
        if minlo is None or lo<minlo:minlo=lo
    assert nc==len(Q)
    bound=F(len(Q))/S
    assert bound==F(rec['bound_exact'])
    integer=bound.numerator//bound.denominator
    assert integer<19
    report.append({'support':s,'hyperplanes':comb(5,s)*2**(s-1),'characters_checked':nc,'upper':integer,'bound':str(bound),'min_fourier_lower':str(minlo)})
    print('PASS',s,'all',nc,'characters; alpha <=',integer,'code <=',81*integer,flush=True)
assert sum(x['hyperplanes'] for x in report)==121
# Exact target: smallest integer N with N^3>81^5.
N=next(n for n in range(1,2000) if n**3>81**5)
assert N==1517
print('PASS all 121 hyperplanes; at most',81*max(x['upper'] for x in report),'words; target',N)
(root/'verified_certificate.json').write_text(json.dumps(report,indent=2))
