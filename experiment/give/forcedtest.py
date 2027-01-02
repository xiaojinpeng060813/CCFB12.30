"""Test whether any of the 24 changed slots can occur in any minimum-cost unforced plan.
This uses only the raw archive, the verified payment, and the 24 candidate indices.
Run fitproof.py first and gramrank.py to interpret the resulting unavoidable omissions.
"""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import sys,json
from fitproof import source,reduced,kernel,less
def constrained(m,R,f,paid):
    # All other paid slots were removed without decreasing local gain.
    # f is a single protected bit or zero. The subtraction c is fixed.
    c=int(bool(f&paid))
    @lru_cache(None)
    def solve(m):
        assert m&f==f
        while True:
            g={r&m for r in R}
            drop=0
            for x,y in combinations(g,2):
                D=x^y
                if D.bit_count()==1 and not D&f:drop|=D
            if not drop:break
            m^=drop
        val=m.bit_count()-len(g)+1-c
        upper,forms=kernel(m,g)
        assert val<=upper-c
        if val==upper-c:return val
        for x,y in combinations(g,2):
            D=x^y
            if D&f:continue
            if less(D,forms,upper-c-val):
                val=max(val,solve(m^D))
                if val==upper-c:break
        return val
    val=solve(m);n=solve.cache_info().currsize;solve.cache_clear()
    return val,n
d=Path(__file__).resolve().parent
P=set(json.loads((d/'fit.pay').read_text()))
changed=set(map(int,(d/'fit.changed').read_text().split()))
h,B,G=source(sys.argv[1])
V=reduced(h,B,G)
assert len(changed)==24 and changed<=V and P<=V and all(len(b&P)<=1 for b in B)
seen=set()
print('endpoint-index slot paid unconstrained constrained loss states')
for i,(L,R)in enumerate(G):
    if not changed.intersection(L):continue
    m=sum(1<<j for j,v in enumerate(L)if v in V)
    paid=sum(1<<j for j,v in enumerate(L)if v in P)
    best,_=constrained(m&~paid,R,0,paid)
    for j,v in enumerate(L):
        if v in changed:
            seen.add(v)
            q,n=constrained((m&~paid)|(1<<j),R,1<<j,paid)
            assert q<best
            print(i,v,(paid>>j)&1,best,q,best-q,n,flush=True)
assert seen==changed
print('all changed slots are absent from every unrestricted optimum')
