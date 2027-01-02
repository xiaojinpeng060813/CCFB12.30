"""Test all degree-tie orders on the 11-edge example in [66], para 0091.
A second implementation uses named vertices and explicit 4-edge sets.
"""
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
from math import comb
U=['u'+str(i)for i in range(1,5)]
V=['v'+str(i)for i in range(1,6)]
E=set((u,'v'+str(k)) for u,cols in zip(U,[[1,2],[1,2],[1,2,3,4],[3,4,5]])for k in cols)
assert len(E)==11
N=defaultdict(set)
for a,b in E:N[a].add(b);N[b].add(a)
R=[set(product(x,y)) for x in combinations(U,2) for y in combinations(V,2) if set(product(x,y))<=E]
assert len(R)==4
by=defaultdict(list)
for i in U+V:by[len(N[i])].append(i)
orders=product(*(permutations(by[d]) for d in sorted(by,reverse=True)))
ids=U+V
expect=[]
for mask in range(512):
 A=set(i for j,i in enumerate(ids) if mask>>j&1)
 expect.append(Counter(e for r in R if all(a in A and b in A for a,b in r) for e in r))
recordsets=Counter()
for z in orders:
 rank={i:j for j,i in enumerate(sum(z,()))}
 records={}
 for shore in (U,V):
  for a,b in combinations(shore,2):
   C=frozenset(i for i in N[a]&N[b] if rank[i]>min(rank[a],rank[b]))
   if len(C)>=2:records[a,b]=C
 assert records['v1','v2']=={'u1','u2'} and len(records)==4
 assert sum(comb(len(c),2) for c in records.values())==4
 recordsets[tuple(sorted((a,b,tuple(sorted(C)))for (a,b),C in records.items()))]+=1
 for mask in range(512):
  A=set(i for j,i in enumerate(ids) if mask>>j&1)
  ans=Counter()
  for (a,b),C in records.items():
   if {a,b}<=A:
    for u,v in combinations(C&A,2):
     for i,j in product([a,b],[u,v]):
      ans[(i,j)if i in U else (j,i)]+=1
  assert ans==expect[mask]
n=sum(recordsets.values())
print('Degree classes',dict(by))
print('Total tie orders',n,'distinct groupings (unordered endpoints)',len(recordsets))
print('Record sets:',recordsets)
print('Masks per order',len(expect),'tested',n*len(expect))
assert n==144 and len(recordsets)==1
print('PASS')
