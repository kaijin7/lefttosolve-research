import itertools,math,collections,json
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).parent
def simplex(A,b,c):
    m,n=len(b),len(c)
    T=[list(map(float,row))+[float(i==j) for j in range(m)]+[float(b[i])] for i,row in enumerate(A)]
    T.append([-float(x) for x in c]+[0.]*m+[0.])
    basis=list(range(n,n+m))
    for it in range(100000):
        j=next((j for j,v in enumerate(T[-1][:-1]) if v<-1e-9),None)
        if j is None:
            sol=[0.]*(m+n)
            for i,k in enumerate(basis):sol[k]=T[i][-1]
            return T[-1][-1],sol[:n],it
        cand=[i for i in range(m) if T[i][j]>1e-9]
        if not cand:raise ValueError('unbounded')
        i=min(cand,key=lambda i:(round(T[i][-1]/T[i][j],12),basis[i]))
        T[i]=[v/T[i][j] for v in T[i]]
        for h in range(m+1):
            if h!=i:
                p=T[h][j]
                if abs(p)>1e-13:T[h]=[x-p*y for x,y in zip(T[h],T[i])]
        basis[i]=j
    raise ValueError('iteration cap')
# Certified intervals: three distinct roots of 8x^3-6x+1.
D=10**12
intervals={0:(F(1),F(1)),1:(F(766044443118,D),F(766044443120,D)),2:(F(173648177666,D),F(173648177668,D)),3:(F(-1,2),F(-1,2)),4:(F(-939692620787,D),F(-939692620785,D))}
def p(x):return 8*x**3-6*x+1
assert all(p(intervals[i][0])*p(intervals[i][1])<0 for i in (1,2,4))
def coslo(k):k=k%9;return intervals[min(k,9-k)][0]
def cosf(k):return math.cos(2*math.pi*k/9)
results=[]
for s in range(1,6):
    orbits=collections.defaultdict(list)
    for e in itertools.product((-1,0,1),repeat=s):
        if any(e):orbits[tuple(sorted((e.count(1),e.count(-1))))].append(e)
    groups=list(orbits.values())
    # All quotient characters: k_i mod 3 equal. Permute and negate.
    K=sorted({min(tuple(sorted(k)),tuple(sorted((-x)%9 for x in k))) for r in range(3) for k in itertools.product(range(r,9,3),repeat=s)})
    def coeff(k,g,cos):return sum(cos(sum(a*b for a,b in zip(k,e))) for e in g)
    A=[[-coeff(k,g,cosf) for g in groups] for k in K]
    b=[1]*len(K);c=list(map(len,groups))
    val,x,it=simplex(A,b,c)
    # f>=0, mix rounded solution with delta to make every Fourier coefficient positive.
    y=[F(round(max(0,v)*10**9),10**9)*F(999999,1000000) for v in x]
    lower=min(1+sum(a*coeff(k,g,coslo) for a,g in zip(y,groups)) for k in K)
    assert lower>=0, (s,lower)
    S=1+sum(a*m for a,m in zip(y,c))
    bound=F(9**s,3**(s-1))/S
    # H has rank 4 in 5 coordinates; inactive factors K3 do not change independence.
    rec={'support':s,'characters':len(K),'variables':len(c),'simplex_iterations':it,'fourier_min_lower':str(lower),'bound_exact':str(bound),'bound_float':float(bound),'integer_upper':bound.numerator//bound.denominator,'f':{str(o):str(a) for o,a in zip(orbits,y)}}
    results.append(rec)
    print(json.dumps(rec),flush=True)
(root/'torsion_lp_results.json').write_text(json.dumps(results,indent=2))
