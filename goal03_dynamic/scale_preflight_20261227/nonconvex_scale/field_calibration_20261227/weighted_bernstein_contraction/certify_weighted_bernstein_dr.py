"""Math-only search for an exact rational univariate degree3 weighted Bernstein SOS.
No physical step. Gram z_{ij}=w_i x_j; coefficient-level equality preserves rank-one relation."""
import numpy as np, itertools, json, sys
from fractions import Fraction
from pathlib import Path
n=3;d=2*n+1
# integer complex Fourier coeff of twice each real basis function.
basis=np.zeros((d,2*n+1),complex);basis[0,n]=2
for k in range(1,n+1):
 basis[2*k-1,n+k]=basis[2*k-1,n-k]=1
 basis[2*k,n+k]=-1j;basis[2*k,n-k]=1j
db=basis*(1j*np.arange(-n,n+1))[None,:]
C=np.stack([np.convolve(basis[i],basis[j])for i,j in itertools.product(range(d),repeat=2)],axis=-1)
D=np.stack([np.convolve(basis[i],db[j])for i,j in itertools.product(range(d),repeat=2)],axis=-1)
# Real symmetric exact integer Gram for 16 times desired inequality.
Q0=np.rint((185*C.conj().T@C-4*D.conj().T@D).real).astype(np.int64)
assert np.max(abs(185*C.conj().T@C-4*D.conj().T@D-Q0))==0
grp={};N=d*d
for a in range(N):
 i,j=divmod(a,d)
 for b in range(N):
  k,l=divmod(b,d);key=tuple(sorted((i,k)))+tuple(sorted((j,l)))
  grp.setdefault(key,[]).append(a*N+b)
groups=list(grp.values());gid=np.empty(N*N,dtype=int)
for k,g in enumerate(groups):gid[g]=k
nmu=np.bincount(gid);qsum=np.bincount(gid,weights=Q0.ravel())
def affine(A):
 q=A.ravel();s=np.bincount(gid,weights=q)
 return (q+((qsum-s)/nmu)[gid]).reshape(N,N)
def psd(A,m=.005):
 lam,U=np.linalg.eigh((A+A.T)/2)
 return (U*np.maximum(lam,m))@U.T
# Douglas–Rachford on affine and positive cone.
z=affine(np.eye(N)*20)
for k in range(30000):
 y=psd(z,.001)
 xx=affine(2*y-z)
 z+=xx-y
 x=affine(y)
 if k%100==0:
  e=np.linalg.eigvalsh(x)[0];print(k,e,flush=True)
  if e>0.0002:break
mineig=float(np.linalg.eigvalsh(x)[0])
if mineig<=0.0001:
 print('SEARCH_FAILED',mineig);sys.exit(0)
# exact rounding and exact affine restoration.
den=10**6;qr=np.rint(x*den).astype(np.int64).ravel()
# sizes divide 4 (actually 1,2,4). Scale by 4den to obtain integer Gram.
qi=4*qr
for g,target in zip(groups,qsum):
 want=int(round(target))*4*den;delta=want-int(qi[g].sum());assert delta%len(g)==0
 qi[g]+=delta//len(g)
G=qi.reshape(N,N);assert np.array_equal(G,G.T)
for g,target in zip(groups,qsum):assert int(qi[g].sum())==int(round(target))*4*den
# exact LDL^T positivity, fraction arithmetic, not relying on approximate min eigen.
L=[[Fraction(int(G[i,j]))for j in range(N)]for i in range(N)]
piv=[]
for k in range(N):
 v=L[k][k];piv.append(v);assert v>0,(k,v)
 for i in range(k+1,N):
  for j in range(i,N):
   L[j][i]-=L[i][k]*L[j][k]/v
 print('pivot',k,float(v/(4*den)),flush=True)
cert=dict(scope='exact SOS weighted degree3 trigonometric Bernstein bound, no physical data',basis=['1','cos1','sin1','cos2','sin2','cos3','sin3'],C1sq="185/4",scale=4*den*64,gram=G.tolist(),min_numeric_eigen=float(np.linalg.eigvalsh(G.astype(float)/(4*den))[0]),exact_LDL_pivots_positive=len(piv),all_coefficient_groups=len(groups))
Path('WEIGHTED_BERNSTEIN_DR_CERTIFICATE.json').write_text(json.dumps(cert,indent=2)+'\n')
print('EXACT_PASS',cert['min_numeric_eigen'],len(piv))
