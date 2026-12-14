from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def fiber(i,N):
 z=np.load(here/f'fiber{i}.npz')
 t,B,co=z['t'],z['B'],z['co']
 center=np.loadtxt(here/'centers.txt')[i]
 lo,hi=-.32-center,.32-center
 roots=[]
 for col in co.T[:112]:
  for a in C.chebroots(col)*4:
   if a.imag==0 and lo<a.real<hi:roots.append(a.real)
 ends=np.sort([lo,*roots,hi])
 valid=(C.chebval((ends[1:]+ends[:-1])/8,co[:,:112][:,~t])<0).all(0)
 pieces=np.sum(valid&~np.r_[False,valid[:-1]])
 u,w=np.polynomial.legendre.leggauss(N)
 a,b=ends[:-1][valid,None],ends[1:][valid,None]
 x=((a+b+(b-a)*u)/2).ravel()
 wt=((b-a)*w/2).ravel()
 r=C.chebval(np.r_[0,x]/4,co)
 flag=np.minimum(r[:112],0)
 assert (flag[~t]<0).all()
 flag[~t]=np.log(-np.expm1(flag[~t]))
 h=r[112]+flag.sum(0)
 p,q=np.logaddexp(r[-2:],-r[-2:])-B[:,None]
 d=p-q
 ell=h[1:]+np.log(wt)
 v=logsumexp(ell+p[1:])-logsumexp(ell+q[1:])
 m=ell+np.logaddexp(p[1:],q[1:])
 m=np.exp(m-logsumexp(m))
 K=lambda y:y*np.tanh(y/2)
 assert abs(m@np.tanh(d[1:]/2)-np.tanh(v/2))<1e-9
 return [i,(~t).sum(),pieces,len(a),d[0],K(d[0]),v,K(v),m@K(d[1:])-K(v),m@x,np.sqrt(m@x**2-(m@x)**2)]
if __name__=='__main__':
 r=np.array([fiber(i,80) for i in range(16)])
 print(np.max(abs(r-np.array([fiber(i,40) for i in range(16)])),axis=0))
 np.savetxt(here/'result.txt',r)
 print(r)
 print(r[::2].mean(0),r[1::2].mean(0))

