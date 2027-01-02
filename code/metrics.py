import csv, sys, statistics
from fractions import Fraction
from pathlib import Path
P=Path(sys.argv[1])
a=list(csv.DictReader((P/'analysis/updated.csv').open()))
b=list(csv.DictReader((P/'code/tables/transforms.csv').open()))
assert len(a)==38 and len(b)==19
vals={}
for r in a:
 key=r['graph'],r['side']
 assert key not in vals
 q,h,t=map(int,[r['Qstar'],r['Lmax'],r['R']])
 assert q>=h>=t>0 and q-h==int(r['Grepair']) and h-t==int(r['Dres'])
 vals[key]=(q-t,q-h,q)
assert set(vals)=={(r['id'],s)for r in b for s in 'XY'}
print('Zero before',sum(g==0 for g,u,q in vals.values()),'new closes',[k for k,(g,u,q) in vals.items()if g and g==u])
pos=[k for k,(g,u,q)in vals.items()if g]
assert len(pos)==29 and sum(g==u for g,u,q in vals.values())==10
def metrics(keys):
 pct=lambda z:100*float(statistics.median(z))
 gap=pct([Fraction(vals[k][1],vals[k][0]) for k in keys if vals[k][0]])
 relative=pct([Fraction(vals[k][1],vals[k][2]) for k in keys])
 return gap,relative
x,y=metrics(pos)
assert f'{x:.2f}'=='78.28' and f'{y:.3f}'=='0.109'
print('positive gaps only',len(pos),'gap recovered %, relative saving %',x,y)
print('all 38, relative saving %',metrics(vals)[1])
loo=[metrics([k for k in pos if k[0]!=r['id']])for r in b]
for i,metric in enumerate(['gap recovered','relative saving']):
 v=[r[i]for r in loo]
 print('leave one whole input out, positive gaps, median '+metric+' %',min(v),max(v))
print('PASS')
