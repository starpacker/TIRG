from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
src=(here.parent/'research033/run.py').read_text()
code="""
from parity_reference import fft,ifft,freq
from numpy.polynomial.hermite_e import hermegauss
def avg(x):return np.mean(x,axis=(-3,-2,-1))
def lower(X,u,v):
 x=ifft(X)
 m=X+d*v
 y=ifft(m)
 q=ifft(freq*m)
 sd=np.sqrt(.246)
 rho=12.99/sd
 tau2=816.942-rho**2
 nodes,weights=hermegauss(4)
 mu=g=k=g2=k2=0
 for z,wt in zip(nodes,weights/np.sqrt(2*np.pi)):
  Y=y+sd*z
  Q=q+rho*z
  h=Y-x
  mu+=wt*avg(d/4*(Q**2+tau2+Q*Y**3/3)-h**3*(x+Y)/24)
  G=d/4*Q*Y**2-h**2*(3*(x+Y)+h)/24
  K=d/2*Q+d/12*Y**3
  g+=wt*G;k+=wt*K
  g2+=wt*avg(G**2+tau2*(d/4*Y**2)**2)
  k2+=wt*avg(K**2+tau2*(d/2)**2)
 mu-=d/4*dot(u,u)
 L=np.sqrt(2*d)*(fft(g)+freq*fft(k))
 ell=np.sqrt(dot(L,L))
 D=L/ell[:,None,None,None]*np.sqrt(2*d)
 e=ifft(D);f=ifft(freq*D)
 cubic=avg(d/12*(q*e**3+3*f*y*e**2)-e**3*((x+y)+3*(y-x))/24)
 plus=np.maximum.reduce([np.zeros_like(mu),mu,mu/2+(ell-cubic)/np.sqrt(2*np.pi)])
 var=ell**2+d*(np.sqrt(g2-avg(g*g))+82*np.sqrt(k2-avg(k*k)))**2
 bound=plus**2/(plus+var+mu**2)
 return np.stack([mu,ell,cubic,plus,var,bound],axis=1)
"""
src=src.replace('rows=[]',code+'\nrows=[]').replace('    for i,','    res=lower(X,u,v)\n    for i,').replace('ww,L,r])','ww,L,r,*res[i]])').replace('ww,L,r\'','ww,L,r,mu,ell,cubic,plus,var,bound\'')
exec(src)
print('improved',sum(w[:,-1]>w[:,9]))
