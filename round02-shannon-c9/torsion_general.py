from torsion_lp import simplex,intervals,coslo,cosf,F,collections,itertools,json,root
def coshi(k):
    k%=9;return intervals[min(k,9-k)][1]
def solve(s):
    def canon(e):return tuple(v%3 for v in e),sum(v//3 for v in e)%3
    forbidden={canon(e) for e in itertools.product((-1,0,1),repeat=s)}
    assert len(forbidden)==3**s
    def key(r,t):
        nr=tuple((-v)%3 for v in r); nt=(-t-sum(v!=0 for v in r))%3
        return min((tuple(sorted(r)),t),(tuple(sorted(nr)),nt))
    orbs=collections.defaultdict(list)
    for r in itertools.product(range(3),repeat=s):
        for t in range(3):
            if any(r) or t:orbs[key(r,t)].append((r,t))
    groups=list(orbs.values())
    sgn=[1 if g[0] in forbidden else -1 for g in groups]
    assert all(all((q in forbidden)==(sign==1) for q in g) for sign,g in zip(sgn,groups))
    K=sorted({min(tuple(sorted(k)),tuple(sorted((-x)%9 for x in k))) for r in range(3) for k in itertools.product(range(r,9,3),repeat=s)})
    def coeff(k,g,cos):return sum(cos(sum(a*b for a,b in zip(k,r))+3*k[0]*t) for r,t in g)
    A=[[-sign*coeff(k,g,cosf) for sign,g in zip(sgn,groups)] for k in K]
    b=[1]*len(K);c=[sign*len(g) for sign,g in zip(sgn,groups)]
    val,x,it=simplex(A,b,c)
    y=[sign*F(round(max(0,v)*10**9),10**9)*F(999999,1000000) for sign,v in zip(sgn,x)]
    lower=min(1+sum(a*coeff(k,g,coslo if a>=0 else coshi) for a,g in zip(y,groups)) for k in K)
    assert lower>=0,(s,lower)
    S=1+sum(a*len(g) for a,g in zip(y,groups));bound=F(3**(s+1))/S
    rec={'support':s,'characters':len(K),'variables':len(c),'simplex_iterations':it,'fourier_min_lower':str(lower),'bound_exact':str(bound),'bound_float':float(bound),'integer_upper':bound.numerator//bound.denominator,'f':{str(o):str(a) for o,a in zip(orbs,y)}}
    print('GENERAL',s,'bound',float(bound),'integer',rec['integer_upper'],flush=True)
    return rec
res=[]
for s in range(1,8):
    res.append(solve(s))
    (root/'torsion_general_results.json').write_text(json.dumps(res,indent=2))
