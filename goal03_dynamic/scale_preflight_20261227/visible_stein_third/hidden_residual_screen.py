"""Reuse archived development Gaussian fields; diagnostic hidden residual only."""
import sys,os,pathlib,ctypes as ct,subprocess,struct,json
import numpy as np
from fractions import Fraction as F
base=pathlib.Path('/tmp/tirg-certificate-20261226');here=pathlib.Path(__file__).resolve().parent
root=pathlib.Path('/tmp/tirg-active/goal03_dynamic')
sys.path[:0]=[str(root/'density_hodge_product'),str(root/'density_replica')]
from contract import entries,group,vectors,hd
from pilot import u,q,modes
for name in ('residual_reference_eval','third_reference_eval'):
 subprocess.run(['cc','-O3','-shared','-fPIC',str(base/(name+'.c')),'-o',str(here/(name+'.so'))],check=True)
p=ct.c_void_p
lib=ct.CDLL(str(here/'residual_reference_eval.so'));third=ct.CDLL(str(here/'third_reference_eval.so'))
for a in (lib,third):a.prepare.argtypes=[ct.c_int,p,p,p];a.fields.argtypes=[ct.c_int,p,p,p,p]
gg=b''.join(g[:123]for g in group);qs=np.array([float(hd.q[k])for k in vectors]);lib.prepare(11592,entries(),gg,qs.ctypes.data)
tab=json.load(open(base/'third_hodge_rank4.json'));raw=bytearray()
for t in tab['table']:
 W=tuple(tuple(x)for x in t['W']);v=F(t['p']);n=len(W);d=n-1
 A={tuple(x):F(a)for x,a,e in t['A']};L=sum(hd.q[x]for x in W)
 K=[0]*50;CS=[0]*5
 for i,z in enumerate(W):
  CS[i]=round((A[z]-v)*2**52)
  for j,z1 in enumerate(W):
   if i!=j:K[5*i+j]=round(d*(A[z]-A[z1])/L*2**52)
 raw+=struct.pack('<B5s2x56q',n,bytes(vectors.index(i)for i in W),round(v*2**52),*CS,*K)
third.prepare(len(tab['table']),bytes(raw),gg,qs.ctypes.data)
mapping=np.array([list(map(tuple,u)).index(k)for k in vectors]);data=np.load(base/'residual_reference_eval.npz')
z=data['z'][:32];n=len(z)
y=np.ascontiguousarray(modes(z)[:,mapping]);a=np.empty_like(y);b=np.empty_like(y);c=np.empty_like(y)
lib.fields(n,y.ctypes.data,a.ctypes.data,b.ctypes.data,c.ctypes.data)
G=a+b+c
third.fields(n,y.ctypes.data,a.ctypes.data,b.ctypes.data,c.ctypes.data);G+=b+c
assert np.max(abs(G-G[:,::-1].conj()))<1e-8
lib.release();third.release()
import conditional_lift as cl
from functools import cache
idx={k:i for i,k in enumerate(vectors)}
@cache
def wick(H):
 if not H:return np.ones(n,dtype=complex)
 k=H[0];R=H[1:];z=y[:,idx[k]]*wick(R)
 for j,x in enumerate(R):
  if x==cl.fh.neg(k):z=z-wick(R[:j]+R[j+1:])/float(cl.q[k])
 return z
out=[];err=[];center=[];mg=[];fn=[]
for k in cl.V:
 M,P0=cl.build(k);p1=cl.product_project(k,M,P0)
 W=np.zeros(n,complex)
 for i,tab in M.items():
  for H,v in tab.items():W+=float(v)*wick(H)*G[:,idx[i]]
 v0=sum(float(v)*wick(H)for H,v in P0.items());p0=sum(float(v)*wick(H)for H,v in p1.items())
 out.append(W+v0);err.append(W+v0-p0);center.append(p0);mg.append(W)
def norm(X):
 X=np.array(X);return float(np.sqrt(np.sum(abs(X)**2)/n))
ret=dict(scope='archived 32 Gaussian rows diagnostic, full hidden residual before conditional projection; not a true bound',n=n,full=norm(out),hidden_residual=norm(err),pure_visible=norm(center),MG=norm(mg))
print(ret,flush=True);(here/'hidden_residual_screen.json').write_text(json.dumps(ret,indent=2)+'\n')
