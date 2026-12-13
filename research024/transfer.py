from pathlib import Path
import runpy,sys
import numpy as np
from scipy.special import logsumexp
root=Path(__file__).resolve().parents[1]
ctx=runpy.run_path(str(root/'research020/reflect.py'))
from parity_reference import mix_front,dot,d,fft,ifft
from posterior_smoothing import B,T,N
g=.02
def zero(z):return z[:,0,0,0].real
def edge(x,y):
 b,f,H=mix_front(x)
 e=np.zeros_like(x);e[:,0,0,0]=1
 b1=-e-fft(ifft(x)**2)/2
 b2=-x/2
 b3=-e/6
 vec=[y-x-d*b,-e-d*b1,-d*b2,-d*b3]
 C=np.zeros((len(x),7))
 for i,u in enumerate(vec):
  for j,v in enumerate(vec):C[:,i+j]+=dot(u,v)
 return (C,np.array(list(map(zero,vec))).T,np.array([g*dot(v,f)/2 for v in vec]).T,
         g*zero(f)/2,g*g*d*dot(f,f)/4,
         np.array([H,-zero(b),-zero(b1)/2,-zero(b2)/3,-zero(b3)/4]).T)
def collect(path):
 X,Z,U,film,S=path
 data=[]
 for j in range(N):
  b,_,_=mix_front(X)
  y=X+d*b+np.sqrt(2*d)*Z[j]
  f=edge(X,y);r=edge(y,X)
  a=f[-1][:,0]-r[-1][:,0]+(f[0][:,0]-r[0][:,0])/(4*d)
  take=U[j]<np.minimum(0,a)
  data.append((zero(X),zero(y),f,r,take))
  X=np.where(take[:,None,None,None],y,X)
 return data
def ev(coeff,i,x,y):
 C,Z,S,k,L,H=[v[i] for v in coeff]
 p=np.polynomial.polynomial.polyval
 return -(p(x,C)+2*y*p(x,Z)+y*y)/(4*d),p(x,S)+k*y,L,p(x,H)
def solve(data,i,h,R,mode):
 def grid(x,idx):
  if h==0 or abs(x)>R or (mode=='wing' and B<=idx<=T):return np.zeros(1)
  return h*np.arange(np.ceil((-R-x)/h),np.floor((R-x)/h)+1)
 # Fix both ends of every retained central state, including rejected ties.
 pinned=set(range(B,T+1)) if mode=='wing' else set()
 for j in reversed(range(N)):
  if not data[j][-1][i] and j+1 in pinned:pinned.add(j)
 for j in range(N):
  if not data[j][-1][i] and j in pinned:pinned.add(j+1)
 x=grid(data[0][0][i],0) if 0 not in pinned else np.zeros(1)
 mass=np.zeros(4)
 for j,(start,end,f,r,take) in enumerate(data):
  y=grid(end[i],j+1) if (not take[i] or j+1 not in pinned) else np.zeros(1)
  l,s,L,H=ev(f,i,x[:,None],y[None,:])
  m,t,M,G=ev(r,i,y[None,:],x[:,None])
  if j==0:
   w=np.broadcast_to(np.exp(-H[:,0]+H.min()),(4,len(x))).copy()
   mass-=H.min()
  a=H-G+m-l
  if take[i]:
   ref=l+np.minimum(a,0)
  else:
   with np.errstate(divide='ignore'):
    ref=l+np.log(-np.expm1(np.minimum(a,0)))
   t,M=s,L
  for k in range(4):
   active=j<T if k<2 else j>=B
   val=ref
   if active:val=ref+(1-2*(k%2))*(s if k<2 else t)-(L if k<2 else M)
   off=val.max()
   mat=np.exp(val-off)
   w1=w[k]@mat if take[i] else w[k]*mat.sum(axis=1)
   norm=w1.sum()
   assert norm>0 and np.isfinite(norm)
   mass[k]+=off+np.log(norm)
   if k==0:W=np.empty((4,len(w1)))
   W[k]=w1/norm
  w=W
  if take[i]:x=y
 delta=logsumexp(mass[:2])-logsumexp(mass[2:])
 return np.tanh(delta/2)
if __name__=='__main__':
 for group,path in enumerate(ctx['paths']):
  data=collect(path)
  S=path[4]
  for i in range(4):
   logs=np.log(np.cosh(g*np.array(S)[::2,i]))-g*g*np.array(S)[1::2,i]/2
   raw=np.tanh((logs[0]-logs[1])/2)
   assert abs(solve(data,i,0,3,'full')-raw)<1e-10
   vals=[solve(data,i,h,3,mode) for mode,h in [('wing',.05),('full',.1),('full',.05),('full',.025)]]
   print('film',4*group+i,raw,*vals,flush=True)
