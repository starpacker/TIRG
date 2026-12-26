"""Single fixed pair witness compact rank7/8 stream, using original incoming enumeration."""
import os,sys,ctypes as ct,subprocess
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np,json
root=Path('/tmp/tirg-active/goal03_dynamic/density_phase_current')
here=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import graph as g
lib=here/'compact_trace.so'
subprocess.run(['cc','-O3','-shared','-fPIC','-I'+str(root),str(here/'compact_trace.c'),'-o',str(lib)],check=True)
a=ct.CDLL(str(lib));P=ct.c_void_p
a.init.argtypes=[P]*3
ip=lambda v:np.array(v,'i4').tobytes()
assert a.init(ip(g.c.w),ip(g.c.q),b''.join(t[:123]for t in g.c.trans))==0
a.setup.argtypes=[ct.c_int,P,ct.c_double,ct.c_double];a.dump.argtypes=[P]*4;a.buildgraph.argtypes=[P];a.operate.argtypes=[P,P];a.adjoint.argtypes=[P,P]
a.startjoin.argtypes=[P,ct.c_char_p];a.inspectrows.argtypes=[ct.c_int]+[P]*3
G=g.Graph(a)
gd=G.vec({bytes.fromhex(t):round(x*1e12)/1e12 for t,_,x in json.loads((root.parent/'density_adjoint4/g.json').read_bytes())})
with np.load(here/'solution.npz')as z:x=z['c'].copy()
for n in (7,8):
 p=here/f'compact{n}.bin';assert not p.exists()
 assert a.startjoin(gd.ctypes.data,os.fsencode(p))==0
 with np.load(here/'static_grid.npz') as f:
  mask=(f['keys']>>56)==n
  keys=f['keys'][mask].copy();lo=f['low'][mask].copy();hi=f['high'][mask].copy()
 vals=np.zeros((len(keys),2),dtype=np.uint64)
 vals[:,0]=lo;vals[:,1]=hi.view(np.uint64)
 a.addinit.argtypes=[ct.c_int,P,P];a.addinit(len(keys),keys.ctypes.data,vals.ctypes.data)
 V=np.zeros(n*9+1);cnt=np.zeros(2,'i8')
 assert a.inspectrows(n,x.ctypes.data,V.ctypes.data,cnt.ctypes.data)==0
 assert not a.endjoin() and a.left()==0
 assert cnt[0]=={7:2361188,8:31142228}[n] and p.stat().st_size==24*cnt[0]
 print(n,cnt.tolist(),np.sqrt(sum(V)),flush=True)
 (here/f'compact{n}.json').write_text(json.dumps(dict(counts=cnt.tolist(),layers=V.tolist()),indent=1))
a.cleanup()
