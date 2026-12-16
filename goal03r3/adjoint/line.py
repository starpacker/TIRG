from cube import *
from pathlib import Path
import ctypes as ct, subprocess, tempfile, time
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
def prepare(rank=13):
 compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
 cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','cc')]
 tmp=tempfile.TemporaryDirectory(prefix='tirg_adj_',ignore_cleanup_errors=True)
 path=Path(tmp.name)/('line.dll' if os.name=='nt' else 'line.so')
 subprocess.run([*cmd,'-std=c++17','-fno-exceptions','-fno-rtti','-O3','-mavx2','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'line.cpp'),'-o',str(path),'-lm'],check=True)
 lib=ct.CDLL(str(path))
 fn=lib.run
 I,P=ct.c_int,ct.c_void_p
 fn.argtypes=[I,I,P,P,P,I,I,I]+[P]*12
 fn.restype=None
 key,id,row=np.unique(np.sort(K[tri],axis=1),axis=0,return_index=True,return_inverse=True)
 mat=cubic[id]
 L,S,R=np.linalg.svd(mat,full_matrices=False)
 assert rank<=16
 left=np.ascontiguousarray(L[:,:rank]*S[:rank])
 right=np.ascontiguousarray(R[:rank])
 diff=np.max(np.abs(left[row]@right-cubic))
 assert diff<1e-12
 col=np.zeros(len(row),dtype=[(v,'i4') for v in 'ijkl']+[('m','f8')])
 for v,u in zip('ijklm',(x,y,122-z,row,mult)):col[v]=u
 def run(X,Y,dX=None,dY=None):
  n=len(X)
  t=0 if dX is None else 1
  values=np.zeros((n,2,3,29) if t else (n,2,64))
  meta=np.zeros((n,7))
  arrays=[np.ascontiguousarray(z) if z is not None else None for z in (X,dX,Y,dY)]
  for m in arrays:
   assert m is None or (m.shape==(n,123) and m.dtype==np.complex128)
  fn(n,t,*(v.ctypes.data for v in force.tables),len(force.tables[1]),len(row),rank,
     *(None if m is None else m.ctypes.data for m in [col,left,right,diag,lap,ztime,*arrays,values,meta]))
  return values,meta
 run.dll=lib
 run.diff=diff
 return tmp,run
if __name__=='__main__':
 tmp,fn=prepare()
 rng=np.random.default_rng(3289)
 n=int(sys.argv[1]) if len(sys.argv)>1 else 64
 data=inputs(rng,n)
 print('SVD max err',fn.diff)
 tic=time.time()
 vals,meta=fn(*data)
 print('secs',n,time.time()-tic,flush=True)
 r,m=fn(*data[:2])
 print('main secs',time.time()-tic)
 print('base rms',np.mean(r*r,(0,2))**.5)
 print('meta',meta.mean(0),np.max(abs(meta[:,:4]-m[:,:4]),0))
 print('line',np.sqrt(np.mean(vals,0)).max(1))
 for a0 in [0.,.25,.5,.75,1.,1.25,1.5,2.]:
  peak=(np.sqrt(vals)@np.power(a0,np.arange(29))).max(2)
  print(a0,peak.mean(0),peak.max(0))
