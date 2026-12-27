from pathlib import Path
import re,random,time,itertools,collections,json
root=Path(__file__).parent
G=[tuple(map(int,line.split())) for line in (root/'baseline_comparators.txt').read_text().splitlines()]
assert len(G)==120
# First layer is a matching: enumerate all 3^12 distinct outputs exactly.
X={0}
for a,b in G[:12]:
    X={x|y for x in X for y in (0,1<<b,(1<<a)|(1<<b))}
def apply_words(X,g):
    a,b=g; t=(1<<a)|(1<<b)
    return {x^t if x&(1<<a) and not x&(1<<b) else x for x in X}
for g in G[12:44]: X=apply_words(X,g)
X=sorted(X); N=len(X)
assert N==5340
print('Exact prefix states',N,flush=True)
B=[]
for i in range(24):
    z=bytearray((N+7)//8)
    for k,x in enumerate(X):
        if x>>i&1:z[k>>3]|=1<<(k&7)
    B.append(int.from_bytes(z,'little'))
def step(st,g):
    a,b=g; st[a],st[b]=st[a]&st[b],st[a]|st[b]
def verify(seq):
    st=B[:]
    for g in seq:step(st,g)
    bad=0
    for a,b in zip(st,st[1:]):bad|=a&~b
    return bad.bit_count()
assert verify(G[44:])==0
assert verify(G[44:-1])>0
print('Baseline valid; final deletion fails',flush=True)
M=(1<<N)-1
rng=random.Random(20261227)
def order(seq):
    pred=[set() for g in seq]; succ=[[] for g in seq]; last={}
    for j,g in enumerate(seq):
        for w in g:
            if w in last:pred[j].add(last[w])
            last[w]=j
        for i in pred[j]:succ[i].append(j)
    ready=[j for j,p in enumerate(pred) if not p]; out=[]
    while ready:
        j=ready.pop(rng.randrange(len(ready)));out.append(seq[j])
        for k in succ[j]:
            pred[k].remove(j)
            if not pred[k]:ready.append(k)
    assert len(out)==len(seq)
    return out
def project(st,W):
    parts=[M]
    for w in W:
        x=st[w]; parts=[p&q for p in parts for q in (~x,x)]
    present=[i for i,p in enumerate(parts) if p]
    cols=tuple(sum(1<<k for k,x in enumerate(present) if x>>(len(W)-1-j)&1) for j in range(len(W)))
    return cols
def st_apply(st,g):
    a,b=g;l=list(st);l[a],l[b]=l[a]&l[b],l[a]|l[b];return tuple(l)
def connected(win,W):
    seen=set(win[0])
    for _ in W:
        for g in win:
            if seen.intersection(g):seen.update(g)
    return len(seen)==len(W)
cache={}; stats=collections.Counter()
def alternatives(st,win):
    W=sorted(set(itertools.chain.from_iterable(win)))
    if len(W)>5 or not connected(win,W):return None,None
    ix={w:i for i,w in enumerate(W)}
    orig=tuple(tuple(ix[w] for w in g) for g in win)
    x=project(st,W); key=(x,orig)
    if key in cache:
        stats['cache_hit']+=1;ret=cache[key]
    else:
        y=x
        for g in orig:y=st_apply(y,g)
        edges=list(itertools.combinations(range(len(W)),2))
        # BFS of exact truth-table transformations; retain shortest path and one neutral alternative.
        layer={x:()}; visited={x}; short=None; neutral=None
        for d in range(1,len(win)+1):
            nxt={}
            for t,p in layer.items():
                for g in edges:
                    u=st_apply(t,g); path=p+(g,)
                    if u==y and path!=orig:
                        if d<len(win):short=path;break
                        neutral=path
                    if d<len(win) and u not in visited:nxt.setdefault(u,path)
                if short is not None:break
            if short is not None:break
            visited.update(nxt);layer=nxt
        if x==y:short=()
        ret=(short,neutral);cache[key]=ret;stats['new_windows']+=1
    return tuple(tuple(W[i] for i in g) for g in ret[0]) if ret[0] is not None else None,tuple(tuple(W[i] for i in g) for g in ret[1]) if ret[1] is not None else None
start=time.monotonic(); seq=G[44:]; trials=0
while time.monotonic()-start<55:
    seq=order(seq);st=B[:];neutrals=[]
    for i in range(len(seq)):
        for k in (2,3,4):
            if i+k>len(seq):continue
            win=seq[i:i+k]; short,neutral=alternatives(st,win)
            if short is not None:
                cand=seq[:i]+list(short)+seq[i+k:]
                assert verify(cand)==0
                print('SUCCESS',44+len(cand),i,k,flush=True)
                (root/'candidate.txt').write_text('sort 24\n'+'\n'.join('%d %d'%g for g in G[:44]+cand)+'\n')
                raise SystemExit(0)
            if neutral is not None:neutrals.append((i,k,neutral))
        step(st,seq[i])
    if neutrals:
        i,k,alt=rng.choice(neutrals);seq=seq[:i]+list(alt)+seq[i+k:];assert verify(seq)==0;stats['neutral_rewrites']+=1
    trials+=1
    if trials%10==0:print('trials',trials,dict(stats),flush=True)
print('NO IMPROVEMENT',trials,dict(stats),flush=True)
(root/'experiment.json').write_text(json.dumps(dict(trials=trials,stats=dict(stats),baseline=120,prefix_states=N,found=False)))
