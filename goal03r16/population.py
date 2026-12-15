"""Fresh Gaussian points, no trajectories. See freeze.md before starting."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
 os.environ[key]='1'
from shift import *
from time import perf_counter
from concurrent.futures import ProcessPoolExecutor
home=Path(__file__).resolve().parent
limits=np.array([2.6,.83,.65,.4])
def price(bl,R):
 Y,Z,p,T=bl
 def quad(A,x):
  return dot(x,cho_solve(cho_factor(A,check_finite=False),x,check_finite=False))
 try:
  Dm=Z.copy()
  Dm[diag]-=T/1.2+.0001
  pay=(quad(Dm,R)+1.e-6)/1.2
  A=Y.copy()
  A[diag]-=.3*T+pay+.0001
  return min(358.,.25*(quad(A,p)+1.e-6))
 except np.linalg.LinAlgError:return 358.
def center(z,N):
 Md,My,parts=make(z,N)
 marginD=lown(Md-np.diag(.16*q+.24+dshift(3.2)))
 marginY=lown(My-np.diag(.24*q+yshift(1.6,parts)))+9.5
 return [*parts,marginD,marginY]
def worker(args):
 idx,number,folder=args
 t=perf_counter()
 seed=int((home/'seed.txt').read_text('ascii').strip(),16)
 rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(idx,)))
 compare=fast_noise()
 out=np.empty((number,3))
 ctr=[]
 for j in range(number):
  z=gsample(rng)
  N,R=compare(z)
  bl,_=fast_blocks(z,N,R)
  p=bl[2]
  out[j]=price(bl,R),dot(p,p/q),dot(z-mean,q*(z-mean))
  if idx<2:ctr.append(center(z,N))
  if (j+1)%2500==0:print('progress',idx,j+1,round(perf_counter()-t,1),flush=True)
 ctr=np.array(ctr)
 assert np.isfinite(out).all() and (out>=0).all() and np.isfinite(ctr).all()
 path=Path(folder)/('part%02d.npz'%idx)
 if path.exists():
  with np.load(path) as old:
   for k0,v in [('y',out),('center',ctr)]:
    np.testing.assert_allclose(old[k0],v,rtol=1.e-7,atol=1.e-9)
 else:np.savez(path,y=out,center=ctr)
 return idx,round(perf_counter()-t,2)
if __name__=='__main__':
 from multiprocessing import freeze_support
 freeze_support()
 folder=home/'raw'
 folder.mkdir(exist_ok=True)
 jobs=[(i,10000,folder) for i in range(32) if '--redo' in sys.argv or not (folder/('part%02d.npz'%i)).exists()]
 with ProcessPoolExecutor(max_workers=int(sys.argv[1])) as pool:
  for it in pool.map(worker,jobs): print('finished',it,flush=True)
