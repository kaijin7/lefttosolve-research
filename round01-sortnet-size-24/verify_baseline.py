from pathlib import Path
from itertools import product
G=[tuple(map(int,line.split())) for line in (Path(__file__).parent/'baseline_comparators.txt').read_text().splitlines()]
assert len(G)==120
assert all(0<=a<b<24 for a,b in G)
assert sorted(x for pair in G[:12] for x in pair)==list(range(24))
X={sum(v for v in vals) for vals in product(*[(0,1<<b,(1<<a)|(1<<b)) for a,b in G[:12]])}
assert len(X)==3**12
def step(xs,g):
    a,b=g
    return {x^((1<<a)|(1<<b)) if x&(1<<a) and not x&(1<<b) else x for x in xs}
for g in G[12:44]: X=step(X,g)
assert len(X)==5340
for g in G[44:-1]: X=step(X,g)
sorted_words={((1<<24)-1)^((1<<i)-1) for i in range(25)}
assert not X<=sorted_words
X=step(X,G[-1])
assert X==sorted_words
print('PASS: known 120-comparator network, exact zero-one coverage; final deletion fails.')
