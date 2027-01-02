"""Verify the two conditional local bounds by searching all first merges.
Uses no null-vector projection pruning, only full binary ranks at each node.
Run from the supplement base with assertions on.
"""
from pathlib import Path
import json,sys
from itertools import combinations
from functools import lru_cache
sys.path.insert(0,'experiment/give')
from fitproof import source,reduced
H,B,G=source('reviewer/inputs/lp_fit1d.tar.gz')
V=reduced(H,B,G)
paid=set(json.loads(Path('experiment/give/fit.pay').read_text()))
dropped=set(json.loads(Path('experiment/give/fit.drop').read_text()))
J=V-dropped
def rank(a):
 piv={}
 for u in a:
    while u:
        i=u&-u
        if i in piv:u^=piv[i]
        else:piv[i]=u;break
 return len(piv)
def check(t,loss):
 L,R=G[t]
 b=lambda S:sum(1<<i for i,v in enumerate(L) if v in S)
 D=b(dropped)
 live=b(V)
 assert D.bit_count()==12 and not D&~live
 money=b(paid)
 def gain(m):
    return (m&~money).bit_count()+1-len({r&m for r in R})
 z=gain(b(J))
 print('endpoint',t,'surviving',live.bit_count(),'paid',money.bit_count(),'deleted paid',(D&money).bit_count(),'witness',z,'goal',z-loss,flush=True)
 # Remove all paid positions except those that might satisfy the condition.
 # A single run covers all possible D pins, even when several are chosen.
 state=live&(~money|D)
 @lru_cache(None)
 def prove(m):
    if not m&D:return
    g={r&m for r in R}
    assert gain(m)<=z-loss,(m,gain(m),z-loss)
    # Dropping paid columns can only decrease the number of traces.
    if (m&~money).bit_count()-rank({r&~money for r in g})<=z-loss:return
    dif={x^y for x,y in combinations(g,2)}
    # A single-difference deletion never hurts unless required for feasibility.
    singleton=sum(d for d in dif if d.bit_count()==1 and not d&D)
    if singleton:
        prove(m^singleton);return
    for d in dif:prove(m^d)
 prove(state)
 print('verified loss at least',loss,'for any nonempty intersection;',prove.cache_info(),flush=True)
for t,v in [(570,1),(571,2)]:check(t,v)

