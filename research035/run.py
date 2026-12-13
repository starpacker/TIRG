import numpy as np,runpy
from pathlib import Path
here=Path(__file__).resolve().parent
z=runpy.run_path(str(here.parent/'research020/reflect.py'))
from parity_reference import mix_front,dot,d,ifft,freq
from numpy.polynomial.hermite_e import hermegauss
def avg(x):return x.mean(axis=(-3,-2,-1))
def shift(x,a):
 X=x.copy()
 X[:,0,0,0]+=a
 return X
def calc(x,a,b,s):
 X=shift(x,a)
 f,F,_=mix_front(X)
 w=f+s*.02*F
 V=w.copy()
 V[:,0,0,0]-=(b-a)/d
 m=x+d*V
 u=ifft(x)
 y=ifft(m)
 q=ifft(freq*m)
 G=mix_front(x)[0]
 offset=d/4*(dot(f,f)-dot(G,G))
 A=a[:,None,None,None]
 B=b[:,None,None,None]
 sd=np.sqrt(.246)
 rho=12.99/sd
 tau=np.sqrt(816.942-rho**2)
 nodes,weights=hermegauss(7)
 mean=g2=p2=r4=p4=0
 for node,wt in zip(nodes,weights/np.sqrt(2*np.pi)):
  Y=y+sd*node
  Q=q+rho*node
  v=Y-u
  t=v+B-A
  p=B+B**3/6+B**2*Y/2+B*Y**2/2
  dp=B**2/2+B*Y
  local=(t**3*(u+Y+A+B)-v**3*(u+Y))/24-d/2*Q*p
  g=(3*t**2*(u+Y+A+B)+t**3-3*v**2*(u+Y)-v**3)/24-d/2*Q*dp
  mean+=wt*avg(local)
  g2+=wt*avg(g*g+(d/2*tau*dp)**2)
  p2+=wt*avg(p*p)
  p4+=wt*avg(p**4)
  r4+=wt*avg((Y**3/3+p)**4)
 var=2*d*(np.sqrt(g2)+82*d/2*np.sqrt(p2))**2
 non=d/4*(r4*p4)**.25
 rms=np.sqrt((offset+mean)**2+var)+non
 def mass(X,w):
  G=mix_front(X)[0]
  c=d*dot(w,w)/4
  L=.175-.00025*(.61*dot(X,X)+.123*(np.sqrt(dot(X,X)*dot(G,G))+dot(X,G)))
  assert min(L)>0
  return L/2*np.exp(-c-.166*np.sqrt(2*c)/L)
 r=mass(X,w)
 l=mass(x,V)
 return np.stack([offset+mean,var,non,rms,r,l,.5*rms**2*(1+1/np.minimum(r,l))],1)
rows=[]
for k,(x,Z,U,*_) in enumerate(z['paths']):
 a=np.zeros(4)
 for n in range(64):
  b=a+d*(2.28-2.68*a)
  for s in [-1,1]:
   for i,line in enumerate(calc(x,s*a,s*b,s)):rows.append([4*k+i,n,s,*line])
  f,F,H=mix_front(x)
  y=x+d*f+np.sqrt(2*d)*Z[n]
  m,_,J=mix_front(y)
  t=U[n]<np.minimum(0,H-J+(dot(y-x-d*f,y-x-d*m)-dot(x-y-d*m,x-y-d*m))/(4*d))
  a=np.where(t,b,a)
  x=np.where(t[:,None,None,None],y,x)
np.savetxt(here/'rows.csv',rows,delimiter=',',header='film,n,s,localMean,varUpper,projection,rms,r,s0,entropy')
w=np.array(rows)
print(np.quantile(w[:,3:],[0,.5,1],axis=0))
for i in range(8):print(i,*[sum(w[(w[:,0]==i)&(w[:,2]==s),-1]) for s in [-1,1]])
