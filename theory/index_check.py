"""Reconstruct the two priority rules as mathematical controls.
No publisher code. Output arrays follow all original edges, in row-major order.
G has n rows given by low-bit-first masks on m columns. Python 3.10+ and SymPy.
"""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter
from sympy import Matrix,eye,zeros
import sys
assert __debug__
def bit(m,i):return (m >> i) & 1
def build(g,m):
    n=len(g)
    E=[(i,u) for i,a in enumerate(g) for u in range(m) if bit(a,u)]
    idx={e:k for k,e in enumerate(E)}
    # direct four-cell rectangle test
    rec=[]
    for i,j in combinations(range(n),2):
        for u,v in combinations(range(m),2):
            four=((i,u),(i,v),(j,u),(j,v))
            if all(e in idx for e in four):
                rec.append(((1<<i)|(1<<j),(1<<u)|(1<<v),tuple(idx[e] for e in four)))
    N=[set()for _ in range(n+m)]
    for i,u in E:N[i].add(n+u);N[n+u].add(i)
    by_degree=sorted(range(n+m),key=lambda x:(-len(N[x]),x))
    def groups(order,shore):
        rank={i:j for j,i in enumerate(order)}
        out=[]
        for i in order:
            if shore is not None and int(i>=n)!=shore:continue
            bins={}
            for t in sorted(N[i]):
                if shore is None and rank[i]>=rank[t]:continue
                for j in sorted(N[t]):
                    if rank[i]<rank[j]:bins.setdefault(j,[]).append(t)
            for j,centers in bins.items():
                if len(centers)<2:continue
                block=[(1<<(t-n),idx[i,t-n],idx[j,t-n]) if i<n
                       else (1<<t,idx[t,i-n],idx[t,j-n]) for t in centers]
                out.append((i<n, ((1<<i)|(1<<j)) >> (n if i>=n else 0),block))
        return out
    def direct(z,w):
        ans=[0]*len(E)
        for a,b,ids in rec:
            if a&z==a and b&w==b:
                for e in ids:ans[e]+=1
        return ans
    def decode(blocks,z,w):
        ans=[0]*len(E)
        for row,ends,block in blocks:
            l,r=(z,w) if row else (w,z)
            if ends&l!=ends:continue
            k=sum(bool(t&r) for t,_,_ in block)
            if k>1:
                for t,e,f in block:
                    if t&r:ans[e]+=k-1;ans[f]+=k-1
        return ans
    return E,direct,decode,(groups(range(n+m),0),groups(range(n+m),1),groups(by_degree,None))
def check(g,m):
    E,f,b,gs=build(g,m)
    n=len(g);ans=[]
    for z in range(1<<n):
        line=[]
        for w in range(1<<m):
            out=f(z,w)
            for G in gs:assert b(G,z,w)==out,(g,z,w,G)
            line.extend(out)
        ans.append(tuple(line))
    return ans
def rank(A):return A.rank()
def basis(A):
    v=A.nullspace()
    return Matrix.hstack(*v) if v else zeros(A.cols,0)
def linear():
    # rows 1,2,3,T,F1,F2,F3
    g=[3,5,6,7,7,7,7]; E,f,_,_=build(g,3)
    ans=check(g,3)
    P=[(i,j) for i,j in combinations(range(7),2) if (g[i]&g[j]).bit_count()>=2]
    S=sorted({(x,g[i]&g[j]) for i,j in P for x in (i,j)})
    D=Matrix([[int(x in (i,j) and g[i]&g[j]==s) for i,j in P] for x,s in S])
    M=Matrix([[int(i==x and q&s==q)for x,s in S] for i in range(7) for q in (3,5,6)])
    T=M*D
    # Independent response matrix, all 8 opposite masks and 18 edges
    F=Matrix([ans[(1<<i)|(1<<j)]for i,j in P]).T
    assert rank(T)==rank(F)==rank(T.col_join(F))==13
    assert [len(P),len(S),rank(D),len(E)]==[18,19,16,18]
    p=eye(18)[P.index((3,4)),:];h=D[S.index((3,7)),:]
    ks={'none':zeros(0,18),'p':p,'h':h,'p+h':p+h,'both':p.col_join(h),'slots':D,'pairs':eye(18)}
    print('reader,within_slot_loss,further_output_loss,width')
    V=basis(D);W=basis(T)
    lifts=D*W
    assert rank(lifts)==3
    expect=[(0,0,13),(1,0,14),(0,1,14),(1,0,14),(1,1,15),(0,3,16),(2,3,18)]
    for (name,L),expected in zip(ks.items(),expect):
        # quotient computed twice: first from nested kernels, then from row stacking
        u=rank(L*V); v=rank(L*W)-u; r=rank(T.col_join(L))
        sr=rank(D.col_join(L))
        assert (u,v,r)==expected and u==sr-rank(D) and r==rank(F.col_join(L))==13+u+v
        print(name,u,v,r,sep=',')
    # All single masks and all multisets of size 2. Check all opposite masks and all edges.
    a=[tuple(bit(z,i)*bit(z,j)for i,j in P)for z in range(128)]
    slots=[tuple(D*Matrix(v)) for v in a]
    pairs=[int((p*Matrix(v))[0]) for v in a]
    counts=Counter()
    for k in (1,2):
        seen1={};seen2={}
        for batch in combinations_with_replacement(range(128),k):
            key=tuple(map(sum,zip(*(ans[z] for z in batch))))
            slot=tuple(map(sum,zip(*(slots[z] for z in batch))))
            pair=sum(pairs[z]for z in batch)
            seen1.setdefault(key,set()).add((slot[S.index((3,7))],pair))
            seen2.setdefault(slot,set()).add(pair)
            counts[k]+=1
        a1=sum(len({p[0]for p in s})>1 for s in seen1.values())
        a2=sum(len(s)>1 for s in seen2.values())
        assert bool(a1)==bool(a2)==(k==2)
        print('batch size, batches, distinct outputs, distinct slots, output classes splitting h, slot classes splitting p:',k,counts[k],len(seen1),len(seen2),a1,a2)
    for x,y in [((24,96),(40,80)),((15,48),(23,40))]:
        add=lambda v,b:tuple(i+j for i,j in zip(v[b[0]],v[b[1]]))
        assert add(ans,x)==add(ans,y)
        s,t=add(slots,x),add(slots,y)
        dp=sum(pairs[z]for z in x)-sum(pairs[z]for z in y)
        dh=s[S.index((3,7))]-t[S.index((3,7))]
        assert (dp,dh,s==t)==((1,0,True) if x[0]==24 else (0,-1,False))
        print('trade',x,y,'delta p,h, equal slots',dp,dh,s==t)
def main():
    g=[3,3,15,28]
    E,f,b,gs=build(g,5)
    assert len(E)==11 and list(map(len,gs))==[4,2,4]
    assert f(15,31)==[2,2,2,2,2,2,1,1,1,1,0]
    check(g,5)
    print('CN119988459A [0091]: rows, edges, blocks X/Y/priority',g,len(E),list(map(len,gs)))
    print('all-active per-edge',f(15,31),'rectangles',sum(f(15,31))//4,'crossed masks',512)
    n,m=4,3
    for g in product(range(1<<m),repeat=n):check(g,m)
    print('all labelled graphs of shape 4x3, masks per graph, crossed cases',2**(n*m),2**(n+m),2**(n*m+n+m))
    linear()
if __name__=='__main__':main()
