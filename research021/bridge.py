from pathlib import Path
import runpy
import numpy as np
from scipy.special import expit,logsumexp
p=Path(__file__).resolve().parents[1]
ctx=runpy.run_path(str(p/'research020/reflect.py'))
globals().update({k:ctx[k] for k in ['paths','d','mix_front','dot','g','T','B','N']})
from parity_reference import freq
def edge(x,y):
 b,f,H=mix_front(x)
 c,w,G=mix_front(y)
 e=y-x-d*b
 u=x-y-d*c
 q=-dot(e,e)/(4*d)
 r=-dot(u,u)/(4*d)
 def score(e,f):
  return g/2*dot(e,f)[:,None]*np.array([1,-1])-g*g*d/4*dot(f,f)[:,None]
 return np.minimum(q,H-G+r),score(e,f),score(u,w),H-G+r-q
for n,(X,Z,U,film,S) in enumerate(paths):
 weights=(g*np.array(S)[::2,:,None]*np.array([1,-1])-g*g*np.array(S)[1::2,:,None]/2).transpose(1,0,2).reshape(4,4)
 prior=weights.copy()
 changes=[[] for _ in range(4)]
 A=1-d*freq
 for j in range(0,N,2):
  x=X
  def step(x,k):
   y=x+d*mix_front(x)[0]+np.sqrt(2*d)*Z[k]
   take=U[k]<np.minimum(edge(x,y)[3],0)
   return np.where(take[:,None,None,None],y,x),take
  y,t=step(x,j)
  X,u=step(y,j+1)
  z=2*A*(x+X)/(1+A*A)-y
  def local(m):
   a,b,c,_=edge(x,m)
   h,e,f,_=edge(m,X)
   return a+h,np.hstack(((b+e)*(j<T),(c+f)*(j>=B)))
  l,w=local(y)
  r,v=local(z)
  D=(r-l)[:,None]
  for i in np.flatnonzero(t&u):
   diff=D[i]+v[i]-w[i]
   weights[i]+=np.logaddexp(0,diff)-np.logaddexp(0,D[i])
   changes[i].append(diff)
   assert np.max(abs((2*A*(x+X)/(1+A*A)-z)[i]-y[i]))<1e-13
 for i in range(4):
  P=np.exp(weights[i]-logsumexp(weights[i]))
  a=expit(np.array(changes[i]).T)
  m=P@a
  C=np.diag(P@(a*(1-a)))+((a-m).T*P)@(a-m)
  s=np.array([1,1,-1,-1])
  c=(P*s)@(a-m)
  b=np.linalg.solve(C,c)
  gain=2*b@c-b@C@b
  assert -1e-12<=gain<=1-(P@s)**2+1e-12
  print('bridge',4*n+i,len(m),np.tanh((logsumexp(prior[i,:2])-logsumexp(prior[i,2:]))/2),P@s,gain,np.linalg.cond(C))
  # Conditional law of all flip bits is a mixture of four products.
  # Jensen lower envelope for its density via weighted geometric mean.
  logs=np.stack([np.log1p(-a),np.log(a)],axis=2)
  avg=np.einsum('i,ijk->jk',P,logs)
  G=np.empty((4,4))
  for k in range(4):
   for l in range(4):
    G[k,l]=np.exp(logsumexp(logs[k]+logs[l]-avg,axis=1).sum())
  vec=P*(s-P@s)
  upper=vec@G@vec
  assert upper>=gain-1e-12
  # Independent enumeration for first 10 bits with all others marginalized.
  import itertools
  F=np.array([np.prod(np.where(bits,a[:,:10],1-a[:,:10]),axis=1) for bits in itertools.product([0,1],repeat=10)])
  exact=np.sum((F@vec)**2/(F@P))
  assert abs((F@P).sum()-1)<1e-12 and exact<=upper+1e-12
  assert c[:10]@np.linalg.solve(C[:10,:10],c[:10])<=exact+1e-12
  print('sandwich',4*n+i,gain,upper,upper-gain,exact)
  residual=0.
  for k in range(4):
   for l in range(4):
    h=logs[k]+logs[l]-avg
    pi=expit(h[:,1]-h[:,0])
    shift=b@(pi-m)
    residual+=P[k]*P[l]*G[k,l]*((s[k]-P@s-shift)*(s[l]-P@s-shift)+(b*b)@(pi*(1-pi)))
  assert residual>=-1e-12
  print('residual',4*n+i,gain,gain+residual,residual)
  third=0.
  for k,l,r in itertools.product(range(4),repeat=3):
   h=logs[k]+logs[l]+logs[r]-2*avg
   third+=vec[k]*vec[l]*P[r]*np.exp(logsumexp(h,axis=1).sum())
  print('dual',4*n+i,2*upper-third,upper,third-upper)
  # U_j = sum N^2 M^j/H^(j+1), multinomial compression
  import math
  moments=[]
  for j in range(7):
   terms=[]
   for comb in itertools.combinations_with_replacement(range(4),j):
    cnt=np.bincount(comb,minlength=4)
    mult=math.factorial(j)/math.prod(math.factorial(x) for x in cnt)
    h=np.einsum('i,ijk->jk',cnt,logs)-(j+1)*avg
    mat=np.exp(np.logaddexp.reduce(logs[:,None]+logs[None,:]+h,axis=-1).sum(axis=-1))
    terms.append(mult*np.prod(P**cnt)*(vec@mat@vec))
   moments.append(math.fsum(terms))
  series=[math.fsum((-1)**j*math.comb(k+1,j+1)*moments[j] for j in range(k+1)) for k in range(7)]
  lo=max([gain]+series[1::2])
  hi=min([gain+residual]+series[::2])
  assert hi>=lo-1e-12
  print('series',4*n+i,lo,hi,hi-lo,series)
  np.savez(p/'research021'/('case%d.npz'%(4*n+i)),logits=weights[i],diff=np.array(changes[i]).T)
