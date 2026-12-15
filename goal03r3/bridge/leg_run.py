"""Reuse linear auxiliary Gaussian anchors, with no evaluation at physical candidates."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import leg_tail as m
import time,sys,hashlib
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent/'leg'
nb=64;pages=512;batch=128
N=nb*pages*batch
seed=33947162686
ranks=np.array([1,5,25,125,500])
radii=np.r_[np.arange(0,1.25,1/16),np.arange(1.25,3,1/8),np.arange(3,5,1/4),np.arange(5,8.01,.5)]
def prepare():
 global tmp,fn
 tmp,fn=m.force.prepare()
def work(i):
 dest=base/('leg%02d.npz'%i)
 if dest.exists():return i,'retained'
 r=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(i,)))
 t=time.monotonic()
 dig=hashlib.sha256()
 bank=[]
 for j in range(pages):
  v=m.kernel(m.aux(r,batch)/np.sqrt(m.Q),m.aux(r,batch)*np.sqrt(.002),radii,fn)
  assert np.isfinite(v).all() and np.min(np.diff(v,axis=-1))>=-1.e-8
  dig.update(v.tobytes())
  bank.append(v)
  if j%16==15:
   # Contiguous order-stat coordinates, retain largest values through next merge
   u=np.ascontiguousarray(np.concatenate(bank).transpose(1,2,3,0))
   k=ranks[-1]
   u.partition(u.shape[-1]-k,axis=-1)
   bank=[u[:,:,:,-k:].transpose(3,0,1,2).copy()]
 assert len(bank)==1
 out=dest.with_suffix('.tmp.npz')
 np.savez_compressed(out,id=i,top=np.sort(bank[0],axis=0)[::-1],sha=dig.hexdigest())
 out.replace(dest)
 return i,round(time.monotonic()-t,1),dig.hexdigest()
def merge():
 dig=[];top=[]
 for i in range(nb):
  with np.load(base/('leg%02d.npz'%i)) as z:
   assert int(z['id'])==i
   top.append(z['top'])
   dig.append(str(z['sha']))
 values=np.sort(np.vstack(top),axis=0)[::-1][ranks-1]
 np.savez_compressed(base.parent/'leg.npz',top=values,sha=dig)
 return values
if __name__=='__main__':
 if sys.argv[1]=='merge':
  print(merge().shape)
 else:
  from concurrent.futures import ProcessPoolExecutor
  base.mkdir(exist_ok=True)
  with ProcessPoolExecutor(max_workers=int(sys.argv[1]),initializer=prepare) as e:
   for row in e.map(work,range(nb)):print(*row,flush=True)
