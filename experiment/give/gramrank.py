"""Check exact rational and modular row-rank bounds on the omitted coordinate maps."""
from fractions import Fraction
from pathlib import Path
def rank(W,p=None):
    M=[[v%p if p else Fraction(v)for v in row]for row in W]
    r=0
    for j in range(len(M)):
        i=next((i for i in range(r,len(M)) if M[i][j]),None)
        if i is None:continue
        M[i],M[r]=M[r],M[i]
        a=M[r];q=pow(a[j],-1,p)if p else 1/a[j]
        for i in range(r+1,len(M)):
            if M[i][j]:
                f=M[i][j]*q
                M[i]=[(v-u*f)%p if p else v-u*f for u,v in zip(a,M[i])]
        r+=1
    return r
logs=Path('raw/comparewitness.log').read_text().splitlines()
active=sorted([list(map(int,z.split())) for z in logs[logs.index('checked slot IDs in the two orders')+1:]])
d=[list(map(int,s.split())) for s in Path('raw/fitgram.txt').read_text().splitlines()]
head,*d=d
assert head[:5]==[113684,4475,64661,64661,44548] and len(d)==24 and all(len(t)==28 for t in d)
assert [t[:3]+[int(t[3]>0)] for t in d]==active
G=[r[4:]for r in d];assert G==list(map(list,zip(*G)))
print('H beta d certified R basis-nnz signed-terms missed',*head)
print('restoration missed_nonzero rational_Gram_rank field_Gram_rank L')
for label,I in [('none',range(24)),('left',range(12,24)),('right',range(12)),('mandatory',[i for i in range(24)if not active[i][3]]),('both',range(0))]:
    A=[[G[i][j]for j in I]for i in I]
    a=rank(A);b=rank(A,2147483647)
    assert a==b
    print(label,sum(G[i][i]!=0 for i in I),a,b,44548+a)
