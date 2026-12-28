"""Reusable evaluation of exact Hodge-vector representation for PSD cross Gram.
No physical data or simulation; input existing conjugate symmetric Fourier X
and actual passive drift P on same states. Returns covector Z (not physical
Fourier vector; latter is Z[...,::-1]).
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
PTH=Path(__file__).parent
MASS=float(F(6547816333015511,2251799813685248))
W=np.array([(i,j,k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25])
K=9*np.sum(W*W,axis=1);N=len(W);SIG=1/(K+MASS);assert N==515 and np.array_equal(W,-W[::-1])
@lru_cache(None)
def load(i):
 B=[];V=[]
 for l in (PTH/f'HODGE_B{i}_RATIONAL.txt').read_text().splitlines()[1:]:
  z=list(map(int,l.split()));k,l,n=z[:3];assert len(z)==n+5;B.append((k,l,tuple(z[3:3+n]),F(*z[-2:])))
 for l in (PTH/f'HODGE_WDIFF{i}_RATIONAL.txt').read_text().splitlines()[1:]:
  z=list(map(int,l.split()));k,n=z[:2];assert len(z)==n+4;V.append((k,tuple(z[2:2+n]),F(*z[-2:])))
 return B,V
def evaluate_vector(X,P,i):
 X=np.asarray(X);P=np.asarray(P);assert X.shape==P.shape and X.shape[-1]==N and np.allclose(X,X[...,::-1].conj(),atol=1e-11,rtol=1e-11)
 assert np.allclose(P,P[...,::-1].conj(),atol=1e-10,rtol=1e-10)
 dG=-P-(K+MASS)*X;Z=np.zeros_like(X,dtype=complex)
 @lru_cache(None)
 def Wick(w):
  if not w:return np.ones(X.shape[:-1])
  j=w[0];v=X[...,j]*Wick(w[1:])
  for h,k in enumerate(w[1:],1):
   if k==N-1-j:v=v-SIG[j]*Wick(w[1:h]+w[h+1:])
  return v
 B,V=load(i)
 for k,l,w,c in B:Z[...,k]+=float(c)*Wick(w)*dG[...,l]
 for k,w,c in V:Z[...,k]+=float(c)*np.prod(X[...,list(w)],axis=-1)
 assert np.allclose(Z,Z[...,::-1].conj(),atol=1e-10,rtol=1e-10)
 return Z
if __name__=='__main__':
 import sys,json
 sys.path.insert(0,str(PTH.parent))
 from static_drift_moment_diagnostic import FieldStrang,PARAM,H,drift
 from static_neutral_skew_passive_poisson import decompose
 M=FieldStrang(5,PARAM[5][0],0,H).model;assert np.array_equal(M.keys,W)
 X=(((K.astype(int)%17+1)/300)+1j*((W[:,0]+2*W[:,1]-3*W[:,2])/400))[None,:]
 B,A=decompose(M,X,drift(M,X));z=np.array([evaluate_vector(X,B,i)[0]for i in range(3)])
 G=np.einsum('ik,jk->ij',z,z.conj()).real;expected=[.0062778166067298806,.007399209302515913,.004331857718662815]
 err=float(np.max(abs(np.max(abs(z),axis=1)-expected)));assert err<1e-11
 (PTH/'HODGE_VECTOR_FIXTURE.json').write_text(json.dumps(dict(scope='deterministic nonphysical full conjugate Fourier vector cross Gram fixture, actual native passive drift−active',max_abs=z.__abs__().max(axis=1).tolist(),max_error=err,physical_Gram=G.tolist()),indent=2)+'\n')
 print(G)
