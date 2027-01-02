# Exhaust all plans for two witnesses. Direct incidence and elimination, no float.
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'reviewer'))
from check_graph import data,rank,match
from itertools import combinations
def verify(g):
 h,u,r,by,b,tests,A,_=data(g)
 all_=set(range(h))
 sup={j for j in all_ if rank(A,all_-{j})==r+len(b)}
 print('masks',g,'H U R',h,u,r,'S',[(x,s) for x,L in enumerate(by) for s,k in L.items() if k in sup])
 bits=[sum(1<<v for v in row) for row in A]
 def cost(z):return u-z.bit_count()+sum(bool(v&z) for v in bits)
 def repair(z):
    j={v for v in sup if z>>v&1}
    return u-len(j)+rank(A,j)
 prices=[cost(z) for z in range(1<<h)]
 S=sum(1<<i for i in sup)
 for pin in [0,1<<by[3][7],1<<by[4][7],1<<by[0][3]]+[sum(1<<i for i in v) for v in b]:
    D={v for v in all_ if pin>>v&1}
    lam=sum(set(v)<=D for v in b)
    opt=min(p for i,p in enumerate(prices) if not i&pin)
    j=[i for i,p in enumerate(prices) if p==opt and not i&pin]
    lo,hi=min(j,key=int.bit_count),max(j,key=int.bit_count)
    assert all(lo&i==lo and hi&i==i for i in j)
    f=min((p for i,p in enumerate(prices) if not i&pin and i&S==S),default=None)
    print('pins',[(x,s) for x,L in enumerate(by) for s,k in L.items() if k in D],'lambda',lam,'Q Llo Lhi minL F (linear)',opt,repair(lo),repair(hi),repair(~pin),f)
    assert opt==len(D)+match([{v:t for v,t in a.items() if v not in D} for a in A],h)[0]-len(b)
    assert (repair(~pin)==r)==(not pin&S)==(f is not None)
    A0=all_-D
    u0=rank(A,A0)
    Sc={v for v in A0 if rank(A,A0-{v})==u0}
    res=[{v:t for v,t in a.items() if v not in D} for a in A if Sc.isdisjoint(a)]
    z0=len(D)+len(A)-len(res)+match(res,h)[0]-len(b)
    alt=sum(1<<i for i in Sc)
    assert z0==min(p for i,p in enumerate(prices) if not i&pin and i&alt==alt)
    assert repair(alt)==repair(~pin)
    print('best attainable linear final width, minimum initial cost',repair(alt),z0)
    if f is not None:
       residual=[{v:t for v,t in a.items() if v not in D} for a in A if sup.isdisjoint(a)]
       assert f==len(D)+len(A)-len(residual)+match(residual,h)[0]-len(b)
 if g[-1]==7:
    trim=sup-{by[3][7]}
    def test(t):
        L=u-len(t)+rank(A,t)
        return u,L,u-L,L-r
    assert test(trim)==(12,11,1,1) and test(sup)==(12,10,2,0)
    print('support truncation',test(trim),test(sup))
for g in [[3,5,6,7,7,7],[3,5,6,7,15,15]]:verify(g)
