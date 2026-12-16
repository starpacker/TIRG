from tail import *
from multiprocessing import get_context
from hashlib import sha256
import json
BLOCK=65536
SIZE=N//BLOCK
ROOT=Path(tempfile.gettempdir())/'tirg_adj_03r3_v1'
Lrisk=17
seed=7132450923574018252160549380
def prep():
 global tmp,fn
 tmp,fn=prepare()
def run(j):
 rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
 out=ROOT/('tail_%03d.npz'%j)
 if out.exists():
  with np.load(out) as data:
   assert data['j']==j and data['top'].shape==(ranks[-1],2,len(grids))
   return
 tic=time.time()
 m=128
 h=sha256()
 buf=[]
 top=np.empty((0,2,len(grids)))
 for k in range(BLOCK//m):
  d=inputs(rng,m)
  co,meta=fn(*d)
  result=evalgrid(co,meta,norm(d[0]))
  assert np.isfinite(result).all() and result.min()>=0.
  h.update(np.ascontiguousarray(result))
  buf.append(result)
  if (k+1)%8==0:
   z=np.vstack(buf+[top])
   top=np.partition(z,-ranks[-1],axis=0)[-ranks[-1]:].copy()
   buf=[]
 assert not buf
 tpath=out.with_suffix('.tmp.npz')
 np.savez_compressed(tpath,j=j,sha=h.hexdigest(),top=np.sort(top,0))
 tpath.replace(out)
 print(j,'sec',round(time.time()-tic,3),time.strftime('%H:%M:%S'),flush=True)
def merge():
 buf=[];sha=[]
 for i in range(SIZE):
  with np.load(ROOT/('tail_%03d.npz'%i)) as data:
   assert data['j']==i
   buf.append(data['top'])
   sha.append(str(data['sha']))
 y=np.vstack(buf)
 assert np.isfinite(y).all()
 top=np.sort(y,0)[-ranks]
 np.savez_compressed(here/'upper.npz',top=top,sha=sha)
 return top
if __name__=='__main__':
 print('n,blocks,grid,risks',N,SIZE,len(grids),len(grids)*2*len(ranks)*np.exp(-Lrisk),flush=True)
 if sys.argv[1]=='merge':merge()
 if sys.argv[1]=='formal':
  ROOT.mkdir(exist_ok=True)
  with get_context('spawn').Pool(int(sys.argv[2]),initializer=prep) as p:
   list(p.imap_unordered(run,range(SIZE)))
  merge()
