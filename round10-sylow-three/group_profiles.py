"""Exact orbit/character constraints preceding the Heisenberg certificate."""
from itertools import product, combinations
from pathlib import Path
import json
root=Path(__file__).parent
# Elementary abelian 3-subgroup rank two.
abelian=[]
for fixed in range(9):
 for regular in range(5):
  for b in product(range(3),repeat=4):
   if fixed+9*regular+3*sum(b)!=38:continue
   fixes=[fixed+3*i for i in b]
   if any(i not in (2,5,8) for i in fixes):continue
   dims=[9 if i==8 else 7 for i in fixes]
   if (sum(dims)-19)%3:continue
   k=(sum(dims)-19)//3
   if any((i-k)%2 or i<k for i in dims):continue
   m=[(i-k)//2 for i in dims]
   if k+2*sum(m)!=19:continue
   abelian.append(dict(fixed=fixed,regular=regular,b=sorted(b),k=k,m=sorted(m)))
abelian=list({json.dumps(r,sort_keys=True):r for r in abelian}.values())
assert len(abelian)==3
# PG(2,3) projective points and lines (kernels of nonzero linear forms).
P=[x for x in product(range(3),repeat=3) if any(x) and next(i for i in x if i)!=2]
L=[{i for i,x in enumerate(P) if sum(a*b for a,b in zip(x,y))%3==0} for y in P]
assert len(P)==len(L)==13 and all(len(l)==4 for l in L)
assert all(sum(i in l and j in l for l in L)==1 for i,j in combinations(range(13),2))
# Representation dimensions force 6 lines with 8 fixed positions.
sizes=[x for x in range(14) if (15+2*x)%9==0]
assert sizes==[6]
sets=[X for X in combinations(range(13),6) if all(len(set(X)&l) in (0,3) for l in L)]
assert not sets
# Nonabelian exponent-three group: enumerate its actual coset actions.
# multiplication law: (x+a,y+b,z+c-y*a), so X Y = Z Y X.
G=list(product(range(3),repeat=3))
one=(0,0,0);Z=(0,0,1)
def mul(u,v):
 x,y,z=u;a,b,c=v
 return ((x+a)%3,(y+b)%3,(z+c-y*a)%3)
def subgroup(g):return frozenset((one,g,mul(g,g)))
def cosets(H):
 todo=set(G);result=[]
 while todo:
  g=min(todo);C=frozenset(mul(g,h) for h in H)
  result.append(C);todo-=C
 return result
def fixes(g,H):return sum(frozenset(mul(g,x) for x in C)==C for C in cosets(H))
lines=[(1,0),(0,1),(1,1),(1,2)]
representatives=[(a,b,0) for a,b in lines]
Z3=subgroup(Z)
H9=[frozenset((a*t%3,b*t%3,z) for t,z in product(range(3),repeat=2)) for a,b in lines]
stabilizers=[frozenset((one,)),Z3]+[subgroup(g) for g in representatives]+H9+[frozenset(G)]
types=[]
for H in stabilizers:
 types.append((27//len(H),fixes(Z,H),tuple(fixes(g,H) for g in representatives)))
assert types[0]==(27,0,(0,0,0,0))
assert types[1]==(9,9,(0,0,0,0))
for i in range(4):
 expected=tuple(3 if j==i else 0 for j in range(4))
 assert types[2+i]==(9,0,expected)
 assert types[6+i]==(3,3,expected)
assert types[-1]==(1,1,(1,1,1,1))
out=[]
def go(i,n,z,F,counts):
 if n>38 or z>5 or any(f>8 for f in F):return
 if i==len(types):
  if n==38 and z in (2,5) and all(f in (2,5,8) for f in F) and F.count(8)==2:
   out.append(counts)
  return
 a,b,c=types[i]
 for j in range((38-n)//a+1):
  go(i+1,n+j*a,z+j*b,[f+j*x for f,x in zip(F,c)],counts+[j])
go(0,0,0,[0]*4,[])
assert len(out)==6
assert all(r[0]==r[1]==0 and sorted(r[2:6])==[0,0,2,2] and r[6:10]==[0]*4 and r[10]==2 for r in out)
result=dict(abelian_rank2=abelian,rank3_candidates=1716,rank3_survivors=len(sets),heisenberg_orbit_types=types,heisenberg_profiles=out)
(root/'group_profiles.json').write_text(json.dumps(result,indent=2))
print('PASS rank2:',abelian)
print('PASS rank3: 1716 subsets tested, none')
print('PASS Heisenberg: six choices of two quotient directions, one orbit profile up to relabeling')
