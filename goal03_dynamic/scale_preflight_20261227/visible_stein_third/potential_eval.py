"""Archived Gaussian screen of positive-polynomial tilt score error.
Not an estimate under actual physical law. Full potential uses exact archived coefficients.
"""
from conditional_lift import *
import ctypes as ct,struct,subprocess
import numpy as np
# potential mass independent reconstruction
raw=bytearray();counts=Counter();mass=Counter()
for W,size in fh.reps():
 n=len(W);k=fh.neg(W[0]);H=W[1:];d=n-1
 C=(hd.e0 if k==O else F()) if d==0 else hd.e1 if d==1 else hd.g(k,*H) if d==2 else F(-1,6) if d==3 else F()
 coeff=(C+fh.P(k,H)+S[W])/n*fac(n)/multi(W)
 b=bytes(fh.index[x]for x in W)
 for I in fh.images(b):
  H=tuple(fh.vectors[x]for x in I)
  if all(i in VS for i in H):continue
  raw+=struct.pack('<B5s2xd',n,I,float(coeff));counts[n]+=1;mass[n]+=coeff*coeff*wc(H)
print('rows',dict(counts),flush=True)
stored=json.load(open(here/'potential_mass.json'))
for n in range(1,6):assert fmt(mass[n])==stored['rank'][str(n)]['hidden']
sys.path.insert(0,str(root/'density_replica'))
from pilot import u,q as rawq,modes
data=np.load('/tmp/tirg-certificate-20261226/residual_reference_eval.npz')
mapping=np.array([list(map(tuple,u)).index(k)for k in fh.vectors])
z=data['z'];n=len(z);x=np.ascontiguousarray(modes(z)[:,mapping]);qs=np.array([float(q[k])for k in fh.vectors])
lib=here/'potential_eval.so'
subprocess.run(['cc','-O3','-shared','-fPIC',str(here/'potential_eval.c'),'-o',str(lib)],check=True)
a=ct.CDLL(str(lib));a.eval.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*4
v=np.empty(n,np.complex128);assert a.eval(n,len(raw)//16,bytes(raw),x.ctypes.data,qs.ctypes.data,v.ctypes.data)==0
assert np.max(abs(v.imag))<1e-10
x=v.real
out=dict(scope='archived Gaussian development rows, not physical conditional error or tail certificate',n=n,rms=float(np.sqrt(np.mean(x*x))),quantiles=[float(t)for t in np.quantile(x,[0,.05,.5,.95,1])],score_factor={})
for m in (1,2,3,4,6,8):
 p=sum(x**k/fac(k)for k in range(2*m+1))
 assert np.min(p)>0
 eta=x**(2*m)/fac(2*m)/p
 out['score_factor'][str(2*m)]=dict(rms=float(np.sqrt(np.mean(eta*eta))),max=float(np.max(eta)))
(here/'potential_eval.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
