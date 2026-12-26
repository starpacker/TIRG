"""Diagnostic common-time signed source for the fixed three-pair finite-lag combination.
Uses original 128-bit lag assembly, applies combo weights before grid rounding.
No bound on dynamic remainder or physical finite-lag sign."""
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from collections import Counter
import numpy as np,ctypes as ct
root=Path('/tmp/tirg-active/goal03_dynamic');here=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'density_phase_lag'))
import static_lag as sl
from static_lag import tr,gr,c,q
sys.path.insert(0,str(root/'density_power_current'))
import static
weights={'ad':F(22893,400000),'ac':F(14053,400000),'dc':F(1,4)}
def data(W,A,B,w):
 K=tr.kernels(A,B)[0]
 @cache
 def ratio(rate):
  lo,hi=tr.simplex(A,B,rate);lo*=10**6*w/K[1];hi*=10**6*w/K[0]
  ss=round((lo+hi)*2**51)
  assert 0<ss<2**63 and max(abs(x-ss)for x in (lo*2**52,hi*2**52))<1
  return ss
 words=[W];coef=[[0,0]]
 for u,v in sorted(tr.marked(W,1).items()):
  if not v:continue
  words.append(u);assert abs(v)<5
  coef.append([round(v*2**58),ratio(sum(q[p]for p in u))])
 return b''.join(bytes(c.id0[p]for p in u).ljust(7,b'\0')+bytes([len(u)])for u in words),np.asarray(coef,'i8')
def create(lib,name,w):
 i,j=map(tr.modes.get,name);X=(j,tr.neg(j));Y=(i,tr.neg(i))
 A,B=sum(q[p]for p in X),sum(q[p]for p in Y)
 (a,x),(b,y)=data(X,A,B,w),data(Y,A,B,w)
 p=ct.c_void_p;jj=ct.c_int;lib.core.argtypes=[jj,jj,p,p,p,p,jj];lib.compress.argtypes=[p,p]
 n=lib.core(len(x),len(y),a,b,x.ctypes.data,y.ctypes.data,16000000);assert n>0,n
 keys=np.empty(n,'u8');z=np.empty((n,2),'i8')
 n1=lib.compress(keys.ctypes.data,z.ctypes.data);assert 0<n1<=n
 print(name,len(x),len(y),n,n1,flush=True)
 return keys[:n1].copy(),z[:n1].copy()
def main():
 vals=[]
 with gr.library('../density_phase_lag/shift')as lib:
  for name,w in weights.items():vals.append(create(lib,name,w))
 # Sum integer grid coefficients using 64-bit limbs. Low limb is unsigned, high limb signed.
 key=np.unique(np.concatenate([x[0]for x in vals]));high=np.zeros(len(key),'i8');low=np.zeros(len(key),'u8')
 for k,v in vals:
  idx=np.searchsorted(key,k);assert np.all(key[idx]==k)
  lo=low[idx].copy();new=lo+v[:,0].view('u8')
  high[idx]+=v[:,1]+(new<lo).astype('i8');low[idx]=new
 V=high.astype('d')*64+low.astype('d')/2**58
 cut=int(np.searchsorted(key,7<<56));src=Counter()
 for n,w in weights.items():
  for u,z in static.source(n).items():src[u]+=float(w*z*10**6)
 for u,z in zip(key[:cut],V[:cut]):src[sl.decode(int(u))]+=float(z)
 with gr.library()as lib:
  G=gr.Graph(lib);X,res=G.solve(src)
 # Don't claim high-degree leakage from this diagnostic; store exact grid for a follow-up audit.
 for n in range(9):
  ix=(key>>56)==n
  print(n,int(ix.sum()),float(np.max(abs(V[ix]))) if ix.any()else 0,flush=True)
 np.savez_compressed(here/'static_grid.npz',keys=key,low=low,high=high)
 np.save(here/'low_trial.npy',X)
 (here/'static_combo.json').write_text(json.dumps(dict(scope='diagnostic common-time source only, no dynamic remainder',weights={k:str(v)for k,v in weights.items()},**res),indent=2))
if __name__=='__main__':main()
