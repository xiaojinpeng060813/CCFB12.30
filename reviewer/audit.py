"""Fit1d construction. Returns slot ordinals for the independent budget check."""
import tarfile, io
from collections import defaultdict, Counter
from itertools import combinations
import numpy as np
from scipy.io import mmread
from scipy.sparse import triu

def matrix(path):
    s=path.name.split('.')[0]
    with tarfile.open(path,'r:gz') as f:
        a=mmread(io.BytesIO(f.extractfile(s+'/'+s+'.mtx').read())).tocsr()
    a.sum_duplicates();a.eliminate_zeros()
    a=a.astype(np.bool_).astype(np.int64)
    a=a[a.getnnz(axis=1)>0,:]; a=a[:,a.getnnz(axis=0)>0]
    return a

def graph(a):
    """Build full signature graphs, signed balance rows and local row catalogues."""
    n=a.shape[1]
    masks=[sum(1<<int(i) for i in col.indices) for col in a.T.tocsr()]
    g=defaultdict(lambda:defaultdict(list))
    w=triu(a.T@a,k=1).tocoo()
    for x,y in zip(w.row[w.data>=2].tolist(),w.col[w.data>=2].tolist()):
        s=masks[x]&masks[y]
        g[s][x].append(y)
        g[s][y].append(x)
    ends=[{} for _ in range(n)]
    bids=[]; h=0
    for s,gr in g.items():
        for x in gr:
            ends[x][s]=h;h+=1
        seen=set()
        for x in gr:
            if x in seen:continue
            colors={x:1}; q=[x]; ok=True
            for y in q:
                for z in gr[y]:
                    if z in colors:
                        if colors[z]==colors[y]:ok=False
                    else:colors[z]=-colors[y];q.append(z)
            seen.update(q)
            if ok:bids.append({ends[y][s]:c for y,c in colors.items()})
    rows=[];cls=[]
    for e in ends:
        if not e:continue
        local_columns=defaultdict(set)
        for s,j in e.items():
            while s:
                least=s&-s
                local_columns[least].add(j)
                s-=least
        lists=Counter(frozenset(t) for t in local_columns.values())
        local=[i&j for i,j in combinations(lists,2) if i&j]
        local.extend(i for i,t in lists.items() if i and t>1)
        cls.extend(local); rows.append(set(local))
    return h,bids,rows,cls,ends

