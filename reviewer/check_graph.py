"""Standalone check of small examples in sections 6–8 and 10. Python 3.10+, stdlib.
Rows are integer masks. Rank by exact integer row operations, no floating arithmetic.
"""
from itertools import combinations,product
from collections import defaultdict
from math import gcd
from fractions import Fraction
def rank(rows,cols=None):
    piv={}
    for r in rows:
        d=dict(r) if cols is None else {a:b for a,b in r.items() if a in cols}
        while d:
            j=min(d)
            if j not in piv:
                piv[j]=d
                break
            v=piv[j];a=d[j]; b=v[j]; g=gcd(a,b);a//=g;b//=g
            if b!=1: d={i:x*b for i,x in d.items()}
            for i,c in v.items():
                y=d.get(i,0)-a*c
                if y: d[i]=y
                elif i in d: del d[i]
    return len(piv)
def kernel(mat,n):
    # Plain rational Gauss-Jordan, used only on the dense/139 check.
    M=[list(map(Fraction,r)) for r in mat]
    piv=[]
    for j in range(n):
        t=len(piv)
        row=next((i for i in range(t,len(M)) if M[i][j]),None)
        if row is None: continue
        M[t],M[row]=M[row],M[t]
        M[t]=[x/M[t][j] for x in M[t]]
        for i in range(len(M)):
            if i!=t and M[i][j]: M[i]=[a-M[i][j]*b for a,b in zip(M[i],M[t])]
        piv.append(j)
    out=[]
    for f in range(n):
        if f in piv: continue
        v=[Fraction(0)]*n;v[f]=Fraction(1)
        for t,j in enumerate(piv): v[j]=-M[t][f]
        out.append(v)
    return out
def correction(A,J,T,H):
    O=sorted(set(range(H))-J)
    Z=kernel([[A[t].get(j,0) for t in sorted(T)] for j in J],len(T))
    W=kernel([[d.get(i,0) for i in O] for t,d in enumerate(A) if t not in T],len(O))
    mat=[[sum(a*A[t].get(i,0)*b for a,t in zip(z,sorted(T)) for b,i in zip(w,O)) for w in W] for z in Z]
    return len(W)-len(kernel(mat,len(W)))
def match(A,H):
    adj=[[] for _ in range(H)]
    for r,d in enumerate(A):
        for i in d: adj[i].append(r)
    own={}
    def aug(i,S):
        if i in S: return False
        S.add(i)
        for r in adj[i]:
            if r not in own or aug(own[r],S):
                own[r]=i
                return True
        return False
    for i in range(H): aug(i,set())
    todo=set(range(H))-set(own.values())
    J=set(todo);T=set()
    while todo:
        i=todo.pop()
        for r in adj[i]:
            T.add(r)
            if own[r] not in J:
                todo.add(own[r]); J.add(own[r])
    assert len(own)==H-len(J)+len(T)
    return len(own),J,T
def bits(x):
    while x:
        yield x & -x
        x&=x-1
def data(rows):
    slots={};byx=[{} for _ in rows];G=defaultdict(lambda:defaultdict(set))
    unfolded=defaultdict(dict)
    for j,(x,y) in enumerate(combinations(range(len(rows)),2)):
        s=rows[x]&rows[y]
        if s.bit_count()<2: continue
        for a,b in [(x,y),(y,x)]:
            G[s][a].add(b)
            byx[a][s]=slots.setdefault((a,s),len(slots))
            for u,v in combinations(bits(s),2): unfolded[a,u|v][j]=1
    R=rank(unfolded.values())
    B=[]
    for s,g in G.items():
        seen=set()
        for x in g:
            if x in seen: continue
            signs={x:1};todo=[x];ok=True
            while todo:
                a=todo.pop()
                for b in g[a]:
                    if b not in signs: signs[b]=-signs[a];todo.append(b)
                    elif signs[b]==signs[a]: ok=False
            if ok: B.append({slots[a,s]:v for a,v in signs.items()})
            seen.update(signs)
    star=[];cls=[]
    for x,L in enumerate(byx):
        memberships=defaultdict(set)
        for s,j in L.items():
            for u in bits(s): memberships[u].add(j)
        C=list({frozenset(t) for t in memberships.values()})
        a=[t&u for t,u in combinations(C,2) if t&u]
        a.extend(t for t in C if list(memberships.values()).count(t)>=2)
        cls.extend({j:1 for j in t} for t in a)
        star.append(set(a))
    H=len(slots); U=H-len(B)
    A=[{j:1 for j in t} for L in star for t in L]+B
    assert R==rank(A)-len(B)
    return H,U,R,byx,B,star,A,cls+B
def perturb(rows):
    H,U,R,byx,B,star,A,Ac=data(rows)
    cols=set(range(H))
    support={j for j in cols if rank(A,cols-{j})==R+len(B)}
    def optimize(force,merge):
        dp={0:0}
        for L,tests in zip(byx,star):
            slots=list(L.values()); req=support&set(slots) if force else set()
            new={}
            for keep in product([0,1],repeat=len(slots)):
                J={j for j,k in zip(slots,keep) if k}
                if not req<=J: continue
                penalty=sum(1<<i for i,g in enumerate(B) if J.intersection(g))
                traces=[t&J for t in tests if t&J]
                cost=(len(set(traces)) if merge else len(traces))-len(J)
                for hit,old in dp.items():
                    m=hit|penalty
                    new[m]=min(new.get(m,10**8),old+cost)
            dp=new
        return min(c+U+h.bit_count() for h,c in dp.items())
    out=[optimize(f,m) for f in [0,1] for m in [0,1]]
    assert match(A,H)[0]-len(B)==out[0]
    return H,U,R,len(support),out
def ring(k):
    n=8**k; m=6**k
    tests=list(product(range(6),repeat=k))
    rows=[(1<<m)-1]*n
    for z in range(n):
        r=sum(1<<i for i,test in enumerate(tests) if all(((z>>(3*j+t//2))&1)==(t%2) for j,t in enumerate(test)))
        rows.extend([r,r])
    l=len(rows);rows+=[0]*(2*l)
    for i in range(l):
        for j,a in enumerate([i,l+(i-1)%l,l+i,2*l+i]):rows[a]|=(15^(1<<j))<<(m+4*i)
    return rows
if __name__=='__main__':
    for b in (0,2):
        print('G'+('3' if b==0 else '4'),perturb([15]*b+[7]*(3-b)+[3,5,6]))
    H,U,R,L,B,T,A,_=data([7,7,7,3,5,6])
    support={j for j in range(H) if rank(A,set(range(H))-{j})==R+len(B)}
    subset=support-{L[0][7]}
    assert len(A)-len(B)==U==12
    assert match(A,H)[0]-len(B)==U
    print('G3 exact and truncated L at all slots',U-len(support)+rank(A,support),U-len(subset)+rank(A,subset))
    H,U,R,_,B,_,_,A=data([13,20,24,31,21,21,12,19,14,11,14,27,6,6,13,22,10])
    nu,J,T=match(A,H);Q=nu-len(B)
    rK=rank((A[i] for i in T),J)
    rC=rank(d for i,d in enumerate(A) if i not in T)
    eta=correction(A,J,T,H)
    assert eta==(len(T)-rK)+(H-len(J)-rC)-(Q-R)
    print('dense 139 H U R Q J T K C eta',H,U,R,Q,len(J),len(T),rK,rC,eta)
    count=0
    for t in range(3,11):
        for b in range(t+1):
            for k in (1,2,3):
                H,U,R,s,obs=perturb([15]*b+[7]*(t-b)+[3,5,6]*k)
                a=int(k==1);e=int(t-b==1)
                rr=U-t+a+e if b<t else U; f=U-t+3*a+e if b<t else U
                assert rr==R and obs==[min(U,f)]*2+[f]*2,(t,b,k,R,rr,obs)
                count+=1
    print('checked configurations',count)
    for k in (1,2):
        rows=ring(k)
        print('ring k rows centers (H,U,R)',k,len(rows),max(rows).bit_length(),data(rows)[:3])
