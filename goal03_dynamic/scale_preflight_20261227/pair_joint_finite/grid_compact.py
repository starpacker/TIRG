"""Compact 24-byte high-rank stream with exact original grid, unchanged price algebra."""
import os,sys,json,hashlib,gzip,ctypes as ct
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
root=Path('/tmp/tirg-active/goal03_dynamic/density_phase_current')
here=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import grids as g
from grids import np,F,G,s
q=np.array(s.q,dtype='i4')
def run_one(a,dest,n,tab,out):
 scalars=np.array([g.fixed(n,j)for j in range(n*9+1)],dtype='i8')
 total=ct.create_string_buffer(16*4*len(scalars));cursor=0;seen=0;sha=hashlib.sha256()
 with (dest/f'compact{n}.bin').open('rb')as f:
  while blob:=f.read(24*65536):
   assert len(blob)%24==0
   sha.update(blob);words=np.frombuffer(blob,'>u8').reshape(-1,3)[:,0].copy()
   if n==7:words-=128
   assert np.all(words[:-1]<words[1:])
   m=len(words);seen+=m
   indices=np.frombuffer(blob,'u1').reshape(-1,24)[:,:n]
   rates=q[indices].sum(axis=1,dtype='i4').copy()
   V=np.frombuffer(blob,'d').reshape(-1,3);t=V[:,2].copy();r=V[:,1].copy();y=np.empty(m,dtype='i8')
   assert not a.grid(m,n,rates.ctypes.data,t.ctypes.data,r.ctypes.data,scalars.ctypes.data,total,y.ctypes.data)
   nxt=int(np.searchsorted(tab['f0'],words[-1],side='right'));slab=tab[cursor:nxt];pos=np.searchsorted(words,slab['f0'])
   assert np.array_equal(words[pos],slab['f0'])and np.all((slab['f1']>0)==(rates[pos]<72000))
   col=slab['f1'].copy();x=slab['f2'].copy();z=y[pos]
   assert not a.accumulate(len(pos),col.ctypes.data,x.ctypes.data,z.ctypes.data,out);cursor=nxt
 assert cursor==len(tab) and seen=={7:2361188,8:31142228}[n]
 data=g.integers(total)
 return dict(hist=[data[j:j+4]for j in range(0,len(data),4)],sha256=sha.hexdigest(),size=len(tab),rows=seen)
g.run_one=run_one
z=g.run(here,here.parent/'band144',19000)
(here/'grids.json.gz').open('xb').write(gzip.compress(json.dumps(z,separators=(',',':')).encode(),mtime=0))
print('grid complete',flush=True)
