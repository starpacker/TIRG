"""Certify every real x, using integer Bernstein weights and exact Cholesky residual checks."""
from pathlib import Path
from math import comb
import numpy as np
here10=Path(__file__).resolve().parent
powers=(0,1,2,4)
def interval(j,i,d=4):
 # x=(j+(j+1)t)/(d(1+t)), t>=0. Normalized coefficient of t^i.
 w=[sum(comb(k,l)*comb(4-k,i-l)*j**(k-l)*(j+1)**l
        for l in range(max(0,i+k-4),min(i,k)+1))*d**(4-k) for k in powers]
 return w,d**4*comb(4,i)
def ray(sign,i,R=6):
 return [sign**k*comb(k,i)*R**(k-i) if k>=i else 0 for k in powers],1
def verify(A,weights):
 w,d=weights
 n=len(A[0])
 assert sum(abs(c)*int(abs(v).max()) for c,v in zip(w,A))<2**62
 Z=sum(c*v for c,v in zip(w,A))//d
 err=1+(sum(map(abs,w))+2*d-1)//(2*d)
 # Floating point used only to propose the integer triangular matrix.
 for b in [35,33,31,29,27]:
  try:L=np.linalg.cholesky(Z.astype(float)-np.eye(n)*(2**b))
  except np.linalg.LinAlgError:continue
  T=np.rint(L).astype(np.int64)
  assert int(abs(T).max())**2*n<2**62
  if int((T*T).sum(1).max())>=2**52:continue
  # Cauchy bounds every partial sum, hence binary64 GEMM is exact.
  X=T.astype(float)
  R=Z-(X@X.T).astype(np.int64)
  assert int(abs(R).max())<2**62//n
  gap=int((2*R.diagonal()-abs(R).sum(1)).min())-n*err
  if gap>0:return gap
 raise ValueError(w,d)
def check(k):
 A=np.load(here10/f'poly{k}.npz')['A']
 assert np.array_equal(A,A.transpose(0,2,1))
 gaps=[]
 for j in range(-24,24):
  for i in range(4):gaps.append(verify(A,interval(j,i)))
  if j%8==0:print('level',k,j,'worst scaled surplus',min(gaps),flush=True)
 gaps.append(verify(A,interval(23,4)))
 for s in [-1,1]:
  for i in (1,2,3,4):gaps.append(verify(A,ray(s,i)))
 print('cap',k,'verified matrices',len(gaps),'minimum diagonal surplus after rounding',min(gaps)/2**40,flush=True)
if __name__=='__main__':
 for k in [3,4]:check(k)
