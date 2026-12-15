"""Stationary continuous B pair transfer. Deterministic, no simulation."""
from mpmath import iv
from math import sqrt as fsqrt
iv.dps=42
R=iv.mpf
sqrt=iv.sqrt
def num(x):
 return x if hasattr(x,'_mpi_') else R(str(x))
def root(x,j):return x**(1/R(j))
def terms(h):
 h=num(h)
 n=(6,12,24)
 u=(12,21,48)
 w=list(map(R,('.115','.195','.92')))
 e=iv.exp(h*81/2)-1
 r=[h*abs(81-2*a)/2 for a in u]
 err=[1-2*b/(iv.exp(b)-iv.exp(-b)) for b in r]
 def jump(l,p):
  cp,v=(8,10500) if p==4 else (48,170000000)
  return root(cp,p)*sqrt(h)*(R(4)/15+4*e/35)+root(R(v)/n[l],p)*h*(R(1)/6+e/12)
 for i,j,l in [(0,1,2),(0,2,1),(1,2,0)]:
  d=w[j]-w[i]
  res=d*(e/6+err[j]/2)+w[i]*(1+e)*err[i]/2
  yield 'DD',2*h*(d/iv.pi+res),(i,j),l,None,0
  yield 'DX',2*h*w[i]*jump(l,4),(i,j),None,None,0
  for a,b in ((i,j),(j,i)):
   y=R('1.631')/n[a]
   yield 'V',2*h*(d/2+res)*sqrt(y),(b,),l,a,6
   yield 'VX',2*h*w[i]*jump(l,6)*root(y**10*R(10500)/n[a],24),(b,),None,a,5

def tangent(A=(.4,.4,.33),B=(.50,.39,.26),h=.004,verbose=False):
 A,B=list(map(num,A)),list(map(num,B))
 rows=[]
 C=[0.]*3
 E=[0.]*3
 for name,t,idx,l,i,p in terms(h):
  base=t
  for k in idx:base*=A[k]
  if l is not None:base*=B[l]
  if i is not None:(C if p==6 else E)[i]+=float(base.b)
  rows.append((name,base,idx,l,i,p))
 # Float support point only. The tangent inequality is valid at any positive point.
 y=[1/3]*3
 for _ in range(30):
  z=[(a/2+5*b/(12*t**(1/12)))**2 for a,b,t in zip(C,E,y)]
  y=[j/sum(z) for j in z]
 y=list(map(num,y))
 c=R(0);V=[R(0)]*3;d=[R(0)]*3;x=[R(0)]*3
 prices={n:R(0) for n in ('DD','DX','V','VX')}
 for name,base,idx,l,i,p in rows:
  f=base if i is None else base*root(y[i]**p,12)
  prices[name]+=f
  a=R(3)/8
  b=R(1)/8
  g=R(p)/12
  c+=f*(1-a*len(idx)-b*int(l is not None)-g)
  for k in idx:d[k]+=f*a/root(A[k]**8,3)
  if l is not None:x[l]+=f*b/B[l]**8
  if i is not None:V[i]+=f*g/y[i]
  if verbose:print(name,idx,l,i,float(f.b))
 c+=max(z.b for z in V)
 cost=c+sum(t*root(v**8,3) for v,t in zip(A,d))+sum(t*v**8 for v,t in zip(B,x))
 return c,d,x,cost,prices,y


def observable(B,h=.004,noise=.001):
 """Upper second moment of the actual camera witness; B bounds L8 per leg."""
 h,noise=num(h),num(noise)
 B=list(map(num,B))
 assert h>0 and noise>=0 and min(B)>0
 w=[]
 for u,a in zip((12,21,48),('-.115','-.195','-.92')):
  v=81-u
  I=(iv.exp(-u*h)-iv.exp(-v*h))/(v-u)
  w.append(h*R(a)/I)
 n=[6,12,24]
 def step(i,p):
  c,v=(8,10500) if p==4 else (48,170000000)
  return root(c,p)*sqrt(h+noise)+h*root(R(v)/n[i],p)
 def leg(i,p):
  from math import comb,factorial
  return root(sum(comb(p//2,j)**2*factorial(j)*noise**j*B[i]**(p-2*j) for j in range(p//2+1)),p)
 L=[leg(i,8) for i in range(3)]
 d=[step(i,4) for i in range(3)]
 e=[root(d[i]*step(i,6)**3,4) for i in range(3)]
 bound=R(0)
 for i in range(3):
  j,l=(i+1)%3,(i+2)%3
  bound+=abs(2*w[i]-sum(w))*L[j]*L[l]*d[i]+abs(w[i])*L[i]*e[j]*e[l]
 coarse=2*sum(map(abs,w))*leg(0,6)*leg(1,6)*leg(2,6)
 return w,min(bound.b,coarse.b)**2

def quote(J,A,B,h=.004,noise=.001):
 """Three D norms (8/3), three X norms (8), J lower. Conditional estimates."""
 c,d,x,cost,prices,y=tangent(A,B,h)
 w,m2=observable(B,h,noise)
 lower=num(h)*(num(J)-cost)
 kl=2*max(R(0),lower.a)**2/m2
 return dict(cost=cost,mean_lower=lower,weights=w,second=m2,kl_lower=kl,components=prices)
def combined(J,linear,c,d,x,h=.004,noise=.001):
 """linear bounds the sum of d*ED^(8/3)+x*EX^8 (no c); use matching tangent constants."""
 c,linear=num(c),num(linear)
 assert min(map(num,d))>=0 and min(map(num,x))>0
 B=[root(linear/num(t),8) for t in x]
 w,m2=observable(B,h,noise)
 lower=num(h)*(num(J)-linear-c)
 kl=2*max(R(0),lower.a)**2/m2
 return dict(cost=linear+c,mean_lower=lower,weights=w,second=m2,kl_lower=kl)

if __name__=='__main__':
 c,d,x,cost,prices,y=tangent()
 print('constant',c)
 print('D',*[float(t.b) for t in d])
 print('X',*[float(t.b) for t in x])
 print('support value',cost,{n:float(t.b) for n,t in prices.items()},[float(t.b) for t in y])
 assert c<R('.000280495') and cost<R('.000752137')
 assert all(a<R(t) for a,t in zip(d+x,['.001050052','.001251190','.003557286','.010520378','.079244144','.155743608']))
 print('illustration only',quote(.001,[.4,.4,.33],[.50,.39,.26]))
 print('illustration combined',combined(.001,.000472,c,d,x))
