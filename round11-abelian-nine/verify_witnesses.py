"""Independent exact verification of the 2- and 3-regular-orbit certificates."""
from itertools import product
from pathlib import Path
import json
root=Path(__file__).parent
def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1
        if a&4:a^=7
        b>>=1
    return r
def inv(a):
    return next(x for x in (1,2,3) if mul(a,x)==1)
forms=((1,0),(0,1),(1,1),(1,2))
def val(ch,a,x,y):
    i,j=forms[ch]
    # GF4 symbol 1 encodes 011; multiplication by omega rotates it.
    return ((0,3,6,5)[a]>>((i*x+j*y)%3))&1
def wt(v,short):
    n=len(v[0])
    return sum(sum(val(ch,v[ch][j],x,y) for ch in range(4))%2 for j in range(n) for x,y in product(range(3),repeat=2))+2*sum(bool(s) for s in short)
def triples(h1,h2,a,b):
    return (a,b,mul(inv(h2),a^mul(h1,b)))
def opts(h1,h2):
    return [(c,d) for c,d in ((1,0),(0,1),(1,1),(1,2),(1,3)) if all(mul(c,a)^mul(d,b) for a,b in product(range(4),repeat=2) if sum(bool(x) for x in triples(h1,h2,a,b))==2)]
def messages(i,j):
    return [divmod(i,16)[0],i%16,j//16,j%16]
def check_three():
    R=json.loads((root/'three_regular_results.json').read_text())
    A=[(1,1,c,d) for c,d in opts(1,1)]
    B=[(h1,h2,c,d) for h1,h2 in product((1,2,3),repeat=2) for c,d in opts(h1,h2)]
    expected=set(product(A,B,B))
    assert len(expected)==648
    done=set();hist={}
    for e in R['witnesses']:
        p=tuple(map(tuple,e['params']))
        assert p in expected and p not in done
        done.add(p);i,j,w=e['bad'];m=messages(i,j)
        assert any(m)
        v=[];small=[]
        for ch,(h1,h2,c,d) in enumerate(((1,1,0,0),)+p):
            a,b=divmod(m[ch],4)
            v.append(triples(h1,h2,a,b))
            if ch:small.append(mul(c,a)^mul(d,b))
        assert wt(v,small)==w<9,(p,w,wt(v,small))
        hist[w]=hist.get(w,0)+1
    assert done==expected
    return dict(covered=len(done),weights=hist)
def check_two():
    R=json.loads((root/'two_regular_results.json').read_text())
    expected=set(product(list(product((1,2,3),repeat=2)),repeat=3))
    done=set();hist={}
    for e in R['witnesses']:
        p=tuple(map(tuple,e['params']))
        assert p in expected and p not in done
        done.add(p);i,j,w=e['bad'];m=messages(i,j)
        assert any(m)
        v=[(m[0],m[0])];small=[]
        for ch,(r,s) in enumerate(p,1):
            a,b=divmod(m[ch],4);v.append((a,b))
            small.extend([a^mul(r,b),a^mul(s,b)])
        assert wt(v,small)==w<9
        hist[w]=hist.get(w,0)+1
    assert done==expected
    return dict(covered=len(done),weights=hist)
res={'three_regular':check_three(),'two_regular':check_two()}
(root/'verified_witnesses.json').write_text(json.dumps(res,indent=2))
print('PASS independent pointwise binary verification:',res)
