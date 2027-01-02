"""Exact rational checks for the record-output extension. Python 3.10+, no data files."""
from itertools import combinations, product
from collections import defaultdict, Counter
from math import gcd
from functools import lru_cache
import sys

def rank(rows):
    # Fraction-free elimination. All scalings are nonzero in Q.
    pivots={}
    for row in sorted(set(map(tuple,rows))):
        a=list(row)
        for j in range(len(a)):
            if not a[j]:continue
            if j not in pivots:
                pivots[j]=a
                break
            b=pivots[j]
            a=[b[j]*x-a[j]*y for x,y in zip(a,b)]
            v=gcd(*a)
            if not v:break
            a=[x//v for x in a]
    return len(pivots)

def rectangles(rows,m):
    return [(p,q) for p in combinations(range(len(rows)),2)
            for q in combinations(range(m),2)
            if all(rows[i]>>j&1 for i,j in product(p,q))]

def mode(rects,owners,side):
    pairs=sorted({r[side] for r in rects})
    n=len(pairs)
    aggregate=defaultdict(lambda:[0]*n)
    split=defaultdict(lambda:[0]*n)
    units=set()
    for r,s in zip(rects,owners,strict=True):
        j=pairs.index(r[side])
        if s==side:units.add(tuple(int(k==j) for k in range(n)))
        for e in product(*r):
            key=e,r[1-side]
            aggregate[key][j]+=1
            split[s,r[s],key][j]+=1
    old={tuple(v) for v in aggregate.values()}
    extra={tuple(v) for v in split.values()}
    # Test equality of the two row spaces, not just equal dimensions.
    assert rank(extra)==rank(old|units)==rank(old|units|extra)
    return rank(old),rank(extra)

def key_case(rows,m,kind):
    rec=rectangles(rows,m)
    if isinstance(kind,str):
        xs=[i for i,t in enumerate(kind)if t=='X']
        ys=[i for i,t in enumerate(kind)if t=='Y']
        assert len(xs)==len(rows) and len(ys)==m
        owners=[int(min(xs[i]for i in p)>min(ys[j]for j in q))for p,q in rec]
    else:
        owners=kind
    (x,u),(y,v)=[mode(rec,owners,i)for i in (0,1)]
    return x,y,u,v,len({(i,r[i])for i,r in zip(owners,rec)})

def cover_check(rows,m):
    rec=rectangles(rows,m)
    X=sorted({p for p,q in rec})
    Y=sorted({q for p,q in rec})
    def unit_cost(s):
        pairs=[X,Y][s]
        agg=defaultdict(lambda:[0]*len(pairs))
        for r in rec:
            for i in r[s]:agg[i,r[1-s]][pairs.index(r[s])]=1
        A=list(agg.values())
        @lru_cache(None)
        def score(T):
            return rank(A+[[int(a==b)for a in pairs]for b in T])
        return score
    f,g=unit_cost(0),unit_cost(1)
    C={}
    for mask in range(1<<len(X)):
        U=frozenset(p for i,p in enumerate(X) if mask>>i&1)
        V=frozenset(q for p,q in rec if p not in U)
        C[mask]=f(U)+g(V)
    for i,j in combinations(C,2):
        assert C[i]+C[j]>=C[i&j]+C[i|j]
    best=min(C.values())
    if all(x==(1<<m)-1 for x in rows) and min(len(rows),m)>=3:
        assert best==min(len(X)+m,len(Y)+len(rows))
    return best

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    total=cases=0
    for rows in product(range(8),repeat=3):
        total+=1
        rec=rectangles(rows,3)
        best=10**9
        for owners in product((0,1),repeat=len(rec)):
            x,y,u,v,c=key_case(rows,3,owners)
            best=min(best,u+v)
            cases+=1
        assert best==cover_check(rows,3)
    print('3x3 labelled graphs, all assignments',total,cases)
    hist=Counter()
    for comb in combinations(range(8),4):
        seq=''.join('X' if i in comb else 'Y'for i in range(8))
        x,y,u,v,c=key_case([15]*4,4,seq)
        assert x==y==4
        hist[u,v,c]+=1
    print('K44 all shore orders, (left,right,records):frequency',sorted(hist.items()))
    assert cover_check([15]*4,4)==10
    for seq in ['XXXXYYYY','YYYYXXXX','XYXYXYXY']:
        print('K44',seq,key_case([15]*4,4,seq))
    for rows,m in [([3,3,15,28],5),([3,5,6,7,7,7,7],3)]:
        r=rectangles(rows,m)
        def priority(side,i):
            deg=rows[i].bit_count() if side==0 else sum(a>>i&1 for a in rows)
            return (-deg,side,i)
        orders=[[0]*len(r),[1]*len(r),[min(priority(s,i) for s in (0,1) for i in a[s])[1] for a in r]]
        for name,seq in zip(['layer X','layer Y','degree'],orders):
            print(rows,name,key_case(rows,m,seq))
    print('PASS')
if __name__=='__main__':main()
