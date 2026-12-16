from full import Full
from cube import *
from pathlib import Path
import ctypes as ct, subprocess, tempfile, time
import galerkin
here=Path(__file__).resolve().parent
q=K+2.
a=np.sqrt(1-.002*q)
def dirs(rng,n):
 return (aux(rng,n)+1j*aux(rng,n))/np.sqrt(2)
def inputs(rng,n):
 X=aux(rng,n)/np.sqrt(q)
 Y=X*a+np.sqrt(v)*aux(rng,n)
 dx=dirs(rng,n)/np.sqrt(q)
 dy=dx*a+np.sqrt(v)*dirs(rng,n)
 return X,Y,dx,dy
def prepare(rank=14,simd=False):
 compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
 cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','cc')]
 tmp=tempfile.TemporaryDirectory(prefix='tirg_weak_',ignore_cleanup_errors=True)
 path=Path(tmp.name)/('line.dll' if os.name=='nt' else 'line.so')
 source=here/('lanes.cpp' if simd else 'weakline.cpp')
 subprocess.run([*cmd,'-std=c++17','-fno-exceptions','-fno-rtti','-O3','-mavx2','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(source),'-o',str(path),'-lm'],check=True)
 lib=ct.CDLL(str(path))
 fn=lib.run
 I,P=ct.c_int,ct.c_void_p
 fn.argtypes=[I,I,P,P,P,I,I,I]+[P]*13
 fn.restype=None
 trial=Full(.83,t=np.arange(64),quadratic=.9)
 ts=np.r_[np.arange(64),127]
 mat=trial.W[galerkin.ix[x,y]][:,ts]
 diag=np.ascontiguousarray(trial.D[ts]);lap=np.ascontiguousarray(2*trial.lap[ts])
 ztime=np.ascontiguousarray(trial.z[ts])
 radial=np.ascontiguousarray(trial.radial[:,ts].T)
 orbit=np.unique(np.sort(np.abs(force.wave),axis=1),axis=0,return_inverse=True)[1]
 keys,id0,row=np.unique(np.sort(orbit[tri],axis=1),axis=0,return_index=True,return_inverse=True)
 assert len(keys)==53
 L,S,R=np.linalg.svd(mat[id0],full_matrices=False)
 assert rank<=16
 left=np.ascontiguousarray(L[:,:rank]*S[:rank])
 right=np.ascontiguousarray(R[:rank])
 diff=np.max(np.abs(left[row]@right-mat))
 right=np.ascontiguousarray(np.row_stack((right,mat[id0])))
 assert diff<1e-12
 col=np.zeros(len(row),dtype=[(v,'i4') for v in 'ijkl']+[('m','f8')])
 for v,u in zip('ijklm',(x,y,122-z,row,mult)):col[v]=u
 def run(X,Y,dX=None,dY=None):
  n=len(X)
  t=0 if dX is None else 1
  values=np.zeros((n,2,3,35) if t else (n,2,64))
  meta=np.zeros((n,14 if t else 7))
  arrays=[np.ascontiguousarray(z) if z is not None else None for z in (X,dX,Y,dY)]
  for m in arrays:
   assert m is None or (m.shape==(n,123) and m.dtype==np.complex128)
  if simd:
   assert n%4==0
   arrays=[None if x is None else np.ascontiguousarray(x.view(float).reshape(-1,4,123,2).transpose(0,2,3,1)) for x in arrays]
  fn(n//4 if simd else n,t,*(v.ctypes.data for v in force.tables),len(force.tables[1]),len(row),rank,
     *(None if m is None else m.ctypes.data for m in [col,left,right,diag,lap,ztime,radial,*arrays,values,meta]))
  if simd:
   def unpack(v):
    return v.reshape(n//4,-1,4).transpose(0,2,1).reshape(v.shape)
   values,meta=map(unpack,(values,meta))
  return values,meta
 run.dll=lib
 run.diff=diff
 return tmp,run
def close(tmp,fn):
 if os.name=='nt':
  import _ctypes
  _ctypes.FreeLibrary(fn.dll._handle)
 tmp.cleanup()
if __name__=='__main__':
 tmp,fn=prepare()
 rng=np.random.default_rng(1856251)
 n=int(sys.argv[1]) if len(sys.argv)>1 else 64
 data=inputs(rng,n)
 print('SVD max err',fn.diff)
 tic=time.time()
 vals,meta=fn(*data)
 print('secs',n,time.time()-tic,flush=True)
 tic=time.time()
 r,m=fn(*data[:2])
 print('main secs',time.time()-tic)
 print('base rms',np.mean(r*r,(0,2))**.5)
 print('meta',meta.mean(0),np.max(abs(meta[:,:4]-m[:,:4]),0))
 print('line',np.sqrt(np.mean(vals,0)).max(1))
 for a0 in [0.,.25,.5,.75,1.,1.25,1.5,2.]:
  peak=(np.sqrt(vals)@np.power(a0,np.arange(35))).max(2)
  print(a0,peak.mean(0),peak.max(0))
 close(tmp,fn)
