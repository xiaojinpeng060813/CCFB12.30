"""Integer lower bound on the unforced objective from the original fit1d archive.
Run python fitproof.py /path/to/fit.tgz in this folder.
A binary rank bound on patterns is not a claim about the field of the graph code.
"""
from pathlib import Path
import sys,itertools,collections,json,hashlib,tarfile,io
from scipy.io import mmread
from itertools import combinations
from functools import lru_cache
def bits(t):
    while t:
        b=t&-t;t-=b;yield b
def source(path):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='7b04248bad3f6609fe8606133d754725c9a37945320fb0bac72bf7df8d1da71f'
    with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz')as file:
        A=mmread(io.BytesIO(file.extractfile('lp_fit1d/lp_fit1d.mtx').read())).T.tocsr()
    A.sum_duplicates();A.eliminate_zeros()
    assert A.shape==(1049,24) and A.nnz==13427
    masks=[sum(1<<int(j) for j in r.indices)for r in A]
    links=collections.defaultdict(lambda:collections.defaultdict(set))
    for j,u in enumerate(masks):
        for i in range(j):
            m=masks[i]&u
            if m.bit_count()>1:
                links[m][i].add(j);links[m][j].add(i)
    slots=sorted((i,m) for m,q in links.items()for i in q)
    ids={s:j for j,s in enumerate(slots)};B=[];G=[]
    for m,q in links.items():
        pending=set(q)
        while pending:
            i=pending.pop();L=[i];color={i:0};ok=True
            for x in L:
                for v in q[x]:
                    if v not in color:L.append(v);pending.remove(v);color[v]=1-color[x]
                    elif color[v]==color[x]:ok=False
            if ok:B.append({ids[i,m]for i in L})
    for _,entries in itertools.groupby(slots,lambda e:e[0]):
        entries=list(entries);L=[ids[e]for e in entries];test=collections.defaultdict(int)
        for j,e in enumerate(entries):
            for a,b in combinations(bits(e[1]),2):test[a+b]|=1<<j
        G.append((L,set(test.values())|{0}))
    return len(slots),B,G
def simplify(full,G):
    while True:
        G={r&full for r in G}
        drop=0
        for a,b in combinations(G,2):
            z=a^b
            if z&(z-1)==0:drop|=z
        if not drop:return full,G
        full^=drop
def reduced(h,B,G):
    V=set(range(h))
    while True:
        old=len(V)
        for L,R in G:
            mask=sum(1<<j for j,v in enumerate(L)if v in V)
            clean,_=simplify(mask,R)
            for b in bits(mask^clean):V.remove(L[b.bit_length()-1])
        for b in B:
            rem=b&V
            if len(rem)==1:V.remove(next(iter(rem)))
        if len(V)==old:return V
# Row-reduce using most significant pivots. Recover the binary nullspace as
# linear forms in free coordinates. A descendant preserving zeros on all
# positions in D loses rank(forms[D]) dimensions of that nullspace.
def kernel(live,G):
    piv={}
    for row in G:
        while row:
            q=1<<(row.bit_length()-1)
            if q not in piv:piv[q]=row;break
            row^=piv[q]
    forms={}
    for b in bits(live):
        if b not in piv:forms[b]=b
        else:
            a=0
            for k in bits(piv[b]^b):a^=forms[k]
            forms[b]=a
    return live.bit_count()-len(piv),forms
def less(D,forms,need):
    pivot={}
    for b in bits(D):
        row=forms[b]
        while row:
            j=row.bit_length()
            if j not in pivot:
                pivot[j]=row
                if len(pivot)>=need:return False
                break
            row^=pivot[j]
    return True
def local(initial,R):
    global calls
    @lru_cache(None)
    def solve(m):
        global calls
        calls+=1
        m,G=simplify(m,R)
        if not m:return 0
        upper,forms=kernel(m,G)
        val=max(0,m.bit_count()-len(G)+1)
        if val==upper:return upper
        # If no row merge occurs, choosing all live coordinates is best.
        # Every other projection omits some full pair difference D.
        for a,b in combinations(G,2):
            D=a^b
            if less(D,forms,upper-val):
                val=max(val,solve(m^D))
                if val>=upper:break
        assert val<=upper
        return val
    ans=solve(initial);solve.cache_clear()
    return ans
def main():
    global calls
    h,B,G=source(sys.argv[1])
    V=reduced(h,B,G)
    paid=json.loads(Path(__file__).with_name('fit.pay').read_text())
    P=set(paid)
    assert len(P)==len(paid) and all(type(v)==int for v in P) and P<=V and P<=set.union(*B)
    assert all(len(b&P)<=1 for b in B)
    print('H beta U live paid',h,len(B),h-len(B),len(V),len(P),flush=True)
    calls=0;LB=h-len(B);largest=0
    for L,R in G:
        live=sum(1<<j for j,i in enumerate(L)if i in V and i not in P)
        before=calls
        LB-=local(live,R)
        largest=max(largest,calls-before)
    print('local programs distinct search states largest search lower bound',len(G),calls,largest,LB)
    dropped=json.loads(Path(__file__).with_name('fit.drop').read_text())
    assert dropped==sorted(set(dropped)) and all(type(v)==int and v in V for v in dropped)
    J=V-set(dropped)
    def price(M):
        distinct=0
        for L,R in G:
            mask=sum(1<<i for i,v in enumerate(L)if v in M)
            distinct+=len({r&mask for r in R})-1
        untouched=sum(not bool(b&M)for b in B)
        return len(M),untouched,distinct,h-len(M)-untouched+distinct
    witness=price(J)
    print('selected untouched distinct upper bound',*witness)
    assert LB==witness[-1]
    # Negative controls and local-pair change. The 60-slot twin rows have identical ordered tests.
    assert G[570][1]==G[571][1] and len(G[570][0])==len(G[571][0])==60
    extra=set(G[570][0]+G[571][0])-J
    print('twin restore changes',len(extra),'selected untouched distinct cost',*price(J|extra))
    assert len(extra)==24 and price(J|extra)[-1]>LB
    assert price(set())[-1]>LB
if __name__=='__main__':main()
