"""Rebuild 19 incidence matrices from authorized input archives. Run from a fresh project root.
Data hashes, cleaning counters and scores. No redistribution of input files or ID mappings.
Pass --fetch only after accepting the individual dataset terms. No overwrites on a mismatch.
"""
import numpy as np, scipy.sparse as sp
from scipy.io import mmread
from pathlib import Path
import csv,hashlib,sys,zipfile,tarfile,gzip,io,urllib.request,datetime as dt
base=Path(__file__).resolve().parent/'tables'
cache=Path('cache');cache.mkdir(exist_ok=True)
data=Path('reconstructed');data.mkdir(exist_ok=True)
names=dict(zip("as733 wcs gnutella caida amazon paths ask math wiki ca ml pa hep last del ken pds fv fit".split(),
"as733.tar.gz wcs.tar.gz gnutella.gz caida.tar.gz amazon.gz wikinet.tar.gz ask.gz math.gz wiki.gz ca.gz ml.zip roadNet-PA.txt.gz cit-HepPh.txt.gz last.zip del.zip ken.tgz pds.tgz fv.tgz fit.tgz".split()))
def sha(b):return hashlib.sha256(b).hexdigest()
def cycles(a,b):
    M=sp.csr_matrix((np.ones(len(a),np.int64),(a,b)))
    if M.shape[0]>M.shape[1]:M=M.T.tocsr()
    total=0
    for j in range(0,M.shape[0],8192):
        G=M[j:j+8192]@M.T
        z=G.data[G.indices<np.repeat(np.arange(j,j+G.shape[0]),np.diff(G.indptr))]
        total+=int(z@(z-1))//2
    return total
def wedge(z):
    d=np.bincount(z);return int(d@(d-1))//2
def man(r):
    g=r['id'];f=cache/names[g]
    if not f.exists() and '--fetch' in sys.argv:
        raw=urllib.request.urlopen(r['url'],timeout=180).read()
        assert sha(raw)==r['source_sha256'],g
        f.write_bytes(raw)
    assert sha(f.read_bytes())==r['source_sha256'],g
    cutoff=original=member='';zero=added=0;xt=yt=nx=ny=''
    if g in {'as733','caida','paths'}:
        with tarfile.open(f) as arc:
            member=min(i for i in arc.getnames() if i.endswith('.txt' if g!='paths' else 'links.tsv'))
            rows=arc.extractfile(member)
            if g=='paths':
                pairs=[line.strip().split(b'\t')[:2] for line in rows if line.strip() and not line.startswith(b'#')]
                x,y=zip(*pairs)
            else:
                x,y=np.loadtxt(rows,usecols=(0,1),dtype=np.int64,unpack=True)
            original=len(x)
            if g=='as733':
                added=len(x);x,y=np.r_[x,y],np.r_[y,x]
    elif g in {'ml','last','del'}:
        member={'ml':'ml-100k/u.data','last':'user_artists.dat','del':'user_taggedbookmarks.dat'}[g]
        with zipfile.ZipFile(f) as arc:
            x,y=np.loadtxt(arc.open(member),skiprows=int(g!='ml'),usecols=(0,1),dtype=np.int64,unpack=True)
            original=len(x)
            if g=='del':
                urls=set(int(line.split(b'\t')[0])for line in arc.read('bookmarks.dat').splitlines()[1:] if line.partition(b'\t')[0].isdigit())
                print(g,'bookmark metadata ids, unused in assignments, assignment ids absent in metadata',len(urls),len(urls-set(y)),len(set(y)-urls),flush=True)
    elif g in {'wcs','ken','fv','pds','fit'}:
        with tarfile.open(f)as arc:
            member=next(i for i in arc.getnames() if i.endswith('.mtx'))
            content=arc.extractfile(member).read()
            assert content.splitlines()[0].endswith(b'general')
            M=mmread(io.BytesIO(content)).tocoo()
            nx,ny=M.shape
            original=M.nnz; M.sum_duplicates()
            assert M.nnz==original,'records with repeated IDs require independent weight audit'
            M.eliminate_zeros();zero=original-M.nnz
            x,y=M.row+1,M.col+1
    else:
        cols=(0,1,2) if g in ('ask','math')else(0,1)
        a=np.loadtxt(f,usecols=cols,dtype=np.int64)
        original=len(a)
        if len(cols)>2:
            xt=int(a[:,2].min());yt=int(a[:,2].max());cutoff=(2*xt+3*yt)//5
            a=a[a[:,2]<cutoff]
        x,y=a[:,0],a[:,1]
    L,i=np.unique(x,return_inverse=True);R,j=np.unique(y,return_inverse=True)
    # Sorted rank within shore. IDs use the original byte string order on paths.
    t=np.unique(i.ravel().astype('int64')*len(R)+j.ravel())
    a,b=t//len(R),t%len(R)
    assert (len(L),len(R),len(a))==tuple(int(r[q])for q in ['X','Y','edges'])
    raw=np.asarray([len(L),len(R),len(a)],dtype='<i4').tobytes()+np.column_stack([a,b+len(L)]).astype('<i4').tobytes()
    assert sha(raw)==r['binary_sha256']
    (data/(g+'.bin')).write_bytes(raw)
    symmetric=np.array_equal(L,R)and np.array_equal(t,np.sort(b*len(L)+a))
    if g=='pa':assert symmetric
    loops=np.count_nonzero(L[a]==R[b])
    wx=wedge(b);wy=wedge(a);count=cycles(a,b)
    assert max(wx,wy)<=30000000
    return [g,names[g],member,original,added,xt,yt,cutoff,nx,ny,zero,len(x),len(x)-len(a),len(L),len(R),len(a),loops,symmetric,wx,wy,count,sha(raw)]
if __name__=='__main__':
    chosen=set(sys.argv[1:])-{'--fetch'}
    assert chosen<=set(names),chosen-set(names)
    with open(data/'transforms.csv','w') as h:
        w=csv.writer(h);w.writerow('id archive member records reverse_appended min_epoch max_epoch exclusive_epoch source_rows source_columns explicit_zero pre_dedup duplicates_removed X Y edges equal_labels symmetric WX WY butterflies binary_sha256'.split())
        for r in csv.DictReader((base/'inputs.csv').open()):
            if chosen and r['id']not in chosen:continue
            row=man(r)
            print(*row,flush=True);w.writerow(row);h.flush()
