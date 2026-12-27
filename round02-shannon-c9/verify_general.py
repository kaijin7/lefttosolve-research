# Independent exact Fourier transform checker. No imports from optimization code.
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import comb
import ast,json
root=Path(__file__).parent
R=10**15
D=10**12
I=[(D,D),(766044443118,766044443120),(173648177666,173648177668),(-D//2,-D//2),(-939692620787,-939692620785)]
def cubic_num(x):return 8*x**3-6*x*D**2+D**3
assert all(cubic_num(I[i][0])*cubic_num(I[i][1])<0 for i in (1,2,4))
assert -D<I[4][0]<I[4][1]<0<I[2][0]<I[2][1]<D//2<I[1][0]<I[1][1]<D
intervals=[I[min(k,9-k)] for k in range(9)]
def neg(q):
    r,t=q
    return tuple((-v)%3 for v in r),(-t-sum(v!=0 for v in r))%3
def key(q):
    r,t=q;u,v=neg(q)
    return min((tuple(sorted(r)),t),(tuple(sorted(u)),v))
def canon(e):return tuple(x%3 for x in e),sum(x//3 for x in e)%3
def add_rot(dst,src,k):
    for j,w in enumerate(src):dst[(j+k)%9]+=w
recs=json.loads((root/'torsion_general_results.json').read_text())
report=[]
for s,rec in enumerate(recs,1):
    points=list(product(range(3),repeat=s))
    eps={canon(e) for e in product((-1,0,1),repeat=s)}
    coeff={ast.literal_eval(k):F(v)*R for k,v in rec['f'].items()}
    assert all(v.denominator==1 for v in coeff.values())
    values={}
    for r in points:
        for t in range(3):
            q=(r,t);values[q]=R if not any(r) and not t else int(coeff[key(q)])
    assert all(v==values[neg(q)] for q,v in values.items())
    assert all(v<=0 for q,v in values.items() if q not in eps)
    assert len(eps)==3**s
    # Character k_i=b+3a_i. First transform the t coordinate, then
    # the s ternary coordinates. Store polynomial coefficients of z^j,
    # z=exp(2*pi*i/9), with all arithmetic in integers mod z^9-1.
    n=3**s;minlo=None;nc=0
    for b in range(3):
        T=[]
        for r in points:
            v=[0]*9
            for t in range(3):v[(b*sum(r)+3*b*t)%9]+=values[r,t]
            T.append(v)
        for h in range(s):
            stride=3**(s-h-1)
            U=[None]*n
            for base in range(0,n,3*stride):
                for j in range(stride):
                    v=[T[base+j+i*stride] for i in range(3)]
                    for a in range(3):
                        dst=[0]*9
                        for i in range(3):add_rot(dst,v[i],3*a*i)
                        U[base+j+a*stride]=dst
            T=U
        for v in T:
            lo=sum(c*intervals[j][0 if c>=0 else 1] for j,c in enumerate(v))
            assert lo>=0,(s,b,lo)
            minlo=lo if minlo is None else min(lo,minlo)
            nc+=1
    assert nc==len(values)
    bound=F(len(values)*R,sum(values.values()))
    assert bound==F(rec['bound_exact'])
    upper=bound.numerator//bound.denominator
    report.append({'support':s,'characters_checked':nc,'upper':upper,'bound':str(bound),'min_fourier_lower':str(F(minlo,R*D))})
    print('PASS support',s,'characters',nc,'upper',upper,flush=True)
dims=[]
for d in range(1,8):
    upper=3**(d-1)*max(r['upper'] for r in report[:d])
    target=next(n for n in range(1,40000) if n**3>81**d)
    assert upper<target
    count=sum(comb(d,s)*2**(s-1) for s in range(1,d+1))
    assert count==(3**d-1)//2
    dims.append({'dimension':d,'hyperplanes':count,'code_upper':upper,'target':target})
    print('PASS dimension',d,'hyperplanes',count,'upper',upper,'target',target,flush=True)
(root/'general_verified.json').write_text(json.dumps({'support':report,'dimensions':dims},indent=2))
print('PASS all dimensions; total hyperplanes',sum(r['hyperplanes'] for r in dims))
