"""General degree weighted Bernstein Gram certificate; rational verification."""
import numpy as np,time,sys,json
from scipy.linalg import eigh
from itertools import product
from pathlib import Path
here=Path(__file__).resolve().parent
deg=int(sys.argv[1]);Csq=int(sys.argv[2]);n=2*deg+1;k=n*n
cf=[{0:2}];df=[{}]
for j in range(1,deg+1):
 cf.extend([{j:1,-j:1},{j:-1j,-j:1j}])
 df.extend([{j:1j*j,-j:-1j*j},{j:j,-j:j}])
def conv(a,b):
 c={}
 for i,x in a.items():
  for j,y in b.items():c[i+j]=c.get(i+j,0)+x*y
 return c
def gram(a,b):
 words=[conv(a[i],b[j])for i,j in product(range(n),repeat=2)]
 arr=[]
 for w in words:
  row=[]
  for v in words:
   z=sum(x*np.conj(v.get(i,0))for i,x in w.items())
   assert z.imag==0;row.append(int(z.real))
  arr.append(row)
 return np.array(arr,dtype=np.int64)
G0=gram(cf,cf);G1=gram(df,cf)
pairs={p:i for i,p in enumerate((i,j)for i in range(n)for j in range(i,n))};npair=len(pairs);ng=npair*npair
def group(i,j):
 a,b=divmod(i,n);c,d=divmod(j,n)
 return npair*pairs[tuple(sorted((a,c)))]+pairs[tuple(sorted((b,d)))]
groups=np.array([group(i,j)for i in range(k)for j in range(k)])
cnt=np.bincount(groups,minlength=ng);assert set(cnt)=={1,2,4}
target=Csq*G0-G1;tg=np.bincount(groups,weights=target.ravel(),minlength=ng).astype(np.int64)
def aff(X):return X+((tg/16-np.bincount(groups,weights=X.ravel(),minlength=ng))/cnt)[groups].reshape(k,k)
eps=.00001;X=target/16;start=time.time()
for j in range(40000):
 A=aff(X);B=2*A-X;val,vec=eigh(B);P=(vec*np.maximum(val,eps))@vec.T;X+=P-A
 if j%100==0:
  lo=eigh(A,subset_by_index=[0,0],eigvals_only=True)[0]
  if j%1000==0:print(deg,Csq,j,lo,time.time()-start,flush=True)
  if lo>eps/2:break
else:print('FAIL numeric search',flush=True);sys.exit(1)
scale=10**8;M=np.rint(A*scale).astype(np.int64);M=(M+M.T)//2
gs=np.bincount(groups,weights=M.ravel(),minlength=ng).astype(np.int64)
Dtot=16*scale*4;I=16*4*M.ravel()+(tg*scale*4-16*4*gs)[groups]//cnt[groups]
assert np.array_equal(I.reshape(k,k),I.reshape(k,k).T)
assert np.array_equal(np.bincount(groups,weights=I,minlength=ng).astype(np.int64),tg*scale*4)
A0=[[int(v)for v in row]for row in I.reshape(k,k)];d=1;piv=[]
for j in range(k):
 piv.append(A0[j][j]);assert piv[-1]>0,(j,piv[-1])
 for i in range(j+1,k):
  for l in range(j+1,k):
   a=A0[i][l]*A0[j][j]-A0[i][j]*A0[j][l];assert a%d==0;A0[i][l]=a//d
 d=A0[j][j]
out=dict(degree=deg,Ctheta2=Csq,denominator=Dtot,matrix=I.reshape(k,k).tolist(),positive_pivots=len(piv),coeff_identities=ng)
(here/f'bernstein_{deg}_{Csq}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
print('CERTIFIED',deg,Csq,len(piv),'elapsed',time.time()-start,flush=True)
