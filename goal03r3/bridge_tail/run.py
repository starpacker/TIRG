"""Reproducible independent static nodes, keeping only required order statistics."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
from tail import aux,k,Q,h,force,kernel
import numpy as np
import time,sys,hashlib
from pathlib import Path
base=Path(__file__).resolve().parent
nb=64
batch=128
pages=512
seed=33947162686
radii=np.r_[np.arange(0,2,1/16),np.arange(2,4,1/8),np.arange(4,8.01,1/4)]
ranks=np.array([1,4,9,21,65,129,257])
N=nb*pages*batch
L=16.
def run(part,formal):
 begin=time.monotonic()
 filename=base/'parts'/('part_%02d.npz'%part)
 if formal and filename.exists():return part,'retained'
 rng=np.random.default_rng(np.random.SeedSequence(seed if formal else 4641387,spawn_key=(part,)))
 dig=hashlib.sha256()
 ans=np.zeros((ranks[-1],2,len(radii)))
 for i in range(pages if formal else 32):
  x=aux(rng,batch)/np.sqrt(Q)
  z=aux(rng,batch)*np.sqrt(2*h)
  v=kernel(x,z,radii,moment)
  assert np.isfinite(v).all() and np.all(v[:,:,1:]>=v[:,:,:-1]-1e-14)
  dig.update(v.tobytes())
  ans=np.partition(np.vstack((ans,v)),-len(ans),axis=0)[-len(ans):]
 top=np.sort(ans,axis=0)[::-1]
 if formal:
  tmp=filename.with_suffix('.tmp.npz')
  np.savez_compressed(tmp,summary=top,part=part,sha=dig.hexdigest())
  tmp.replace(filename)
  return part,round(time.monotonic()-begin,2),dig.hexdigest()
 else:
  return (time.monotonic()-begin,top[ranks-1,:,::8].round(6))
def work(part):
 return run(part,True)
def prepare():
 global meta,moment
 meta,moment=force.prepare()
if __name__=='__main__':
 if sys.argv[1]=='pilot':
  prepare()
  print(run(0,False))
 elif sys.argv[1]=='formal':
  # Chunks use fixed independent generators. The C operator has no mutable globals.
  from concurrent.futures import ProcessPoolExecutor
  (base/'parts').mkdir(exist_ok=True)
  with ProcessPoolExecutor(max_workers=int(sys.argv[2]),initializer=prepare) as e:
   for result in e.map(work,range(nb)):print(*result,flush=True)
