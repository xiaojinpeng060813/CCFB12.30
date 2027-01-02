"""Independent saturation audit. Run from supplement root. No import of fitproof.py."""
from pathlib import Path
import sys,json
sys.path.insert(0,'reviewer')
from audit import matrix,graph
from itertools import combinations
key=Path('reviewer/inputs/lp_fit1d.tar.gz')
h,b,rows,_,ends=graph(matrix(key))
ids=[e[s] for e in ends for s in sorted(e)]
def read(k):
 a=json.loads(Path('experiment/give/fit.'+k).read_text())
 assert len(set(a))==len(a) and all(type(x)==int and 0<=x<h for x in a)
 return {ids[x] for x in a}
P=read('pay')
V=set(range(h))
terms=[g|{frozenset()} for g in rows]+[{frozenset(a),frozenset()} for a in b]
while True:
 removals=set()
 for g in terms:
    for r,t in combinations(g,2):
        if len(r^t)==1:removals|=r^t
 if not removals:break
 assert removals<=V
 V-=removals
 terms=[{r-removals for r in g} for g in terms]
 terms=[g for g in terms if len(g)>1]
J=V-read('drop')
assert P<=V and len(P)==sum(len(P.intersection(a)) for a in b)
assert all(len(P.intersection(a))<=1 and bool(J.intersection(a))==(len((J&P).intersection(a))==1) for a in b)
def score(S):
 touched=sum(not S.isdisjoint(z) for z in b)
 t=sum(len({r&S for r in g if r&S}) for g in rows)
 val=h-len(b)-len(S)+t+touched
 print('slots, untouched, traces, cost',len(S),len(b)-touched,t,val,flush=True)
 return val
res=score(J)
rest=[e for e in ends if e]
twins=[set(rest[i].values()) for i in (570,571)]
for y in [J|twins[0],J|twins[1],J|twins[0]|twins[1]]:score(y)
print('paired deletion counts',*[len(a-J) for a in twins],flush=True)
def nullity(m,mat):
 piv={}
 for v in mat:
    while v:
        q=v&-v
        if q not in piv:piv[q]=v;break
        v^=piv[q]
 return m.bit_count()-len(piv)
# To exclude a strict improvement, test the exact binary nullity of each candidate.
# Eliminate dominated branches if a smaller difference already covers them.
def upper(M,T,goal):
 global calls,branches
 seen=set()
 def go(m):
    global calls,branches
    if m in seen:return
    seen.add(m)
    g={r&m for r in T}
    calls+=1
    assert m.bit_count()-len(g)+1<=goal
    if nullity(m,g)<=goal:return
    branches+=1
    dif={u^v for u,v in combinations(g,2)}
    drop=sum(d for d in dif if d.bit_count()==1)
    if drop:
        go(m^drop);return
    for d in dif:
        if d.bit_count()<=goal and nullity(m^d,{r&(m^d) for r in g})>goal:go(m^d)
        elif d.bit_count()>goal:go(m^d)
 go(M)
calls=branches=total=0
for i,g in enumerate(rows):
  U=(set().union(*g)&V)-P
  names={v:1<<j for j,v in enumerate(sorted(U))}
  T={sum(names[v] for v in (r&U)) for r in g}|{0}
  val=len(U&J)-len({r&J for r in g if r&J})
  assert val>=0
  assert val==len(U&J)-len({r&J&U for r in g if r&J&U})
  total+=val
  upper((1<<len(names))-1,T,val)
  if i%100==0:print('through',i,'states',calls,'branches',branches,flush=True)
assert h-len(b)-total==res
print('H beta kept paid gain matched',h,len(b),len(V),len(P),total,res)

