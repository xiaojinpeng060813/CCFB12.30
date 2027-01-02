# Independent reconstruction, no user-level records written.
from pathlib import Path
from collections import Counter
import csv,gzip,sqlite3,zipfile
source=Path('private/cache')
db=sqlite3.connect(':memory:')
db.execute('PRAGMA temp_store=MEMORY')
db.execute('create table bookmarks (u integer,b integer,t integer, fullrow blob)')
with zipfile.ZipFile(source/'del.zip') as z, z.open('user_taggedbookmarks.dat')as f:
 assert next(f).startswith(b'userID\tbookmarkID\ttagID\t')
 def process():
  for x in f:
   row=x.rstrip(b'\r\n'); fields=row.split(b'\t')
   assert len(fields)==9
   yield int(fields[0]),int(fields[1]),int(fields[2]),row
 db.executemany('insert into bookmarks values (?,?,?,?)',process())
def scalar(sql):return db.execute(sql).fetchone()[0]
print('Delicious, independent SQLite aggregation.')
for cols in ['fullrow','u,b,t','u,b','u','b']:
 print('unique',cols,scalar('select count(*) from (select distinct '+cols+' from bookmarks)'))
s=scalar('select count(*) from bookmarks');n=scalar('select count(*) from (select distinct u,b from bookmarks)')
p=scalar('select count(*) from (select u,b from bookmarks group by u,b having count(*)>1)')
print('events,edge_count,collapsed_surplus,multi_event_pairs',s,n,s-n,p)
assert (s,n,s-n)==(437593,104799,332794)
db.execute('drop table bookmarks')
db.execute('create table events (x integer,y integer,t integer)')
with gzip.open(source/'math.gz')as f:
 db.executemany('insert into events values (?,?,?)',(tuple(map(int,line.split()))for line in f if not line.startswith(b'#') and line.strip()))
start,end,N=db.execute('select min(t),max(t),count(*) from events').fetchone()
T=start+(3*(end-start))//5
k=scalar(f'select count(*) from events where t < {T}')
n=scalar(f'select count(*) from (select distinct x,y from events where t<{T})')
print('MathOverflow time_min,time_max,cutoff,full_records,window_records,unique_pairs,collapsed_surplus',start,end,T,N,k,n,k-n)
assert (N,T,k,n)==(506550,1376034608,333216,164340)
print('PASS')

