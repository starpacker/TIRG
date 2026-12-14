from pathlib import Path
here=Path(__file__).resolve().parent
code111=(here.parent/'research111/run.py').read_text()
code111=code111.replace('w/np.sqrt(dot(w,w))[0]','discard(x,w/std)')
exec(code111.split('out=[]')[0])
def normal(x):
 v=(freq-1)**2*x
 n=np.sqrt(dot(v,v))[0]
 if n==0:
  v[:,0,0,0]=1
  return v
 return v/n
def house(e,z):
 w=e.copy()
 w[:,0,0,0]-=1
 return z-dot(w,z)[0]*w if e[0,0,0,0]==0 else z
def discard(x,z):
 e=normal(x)
 u=house(e,z)
 assert np.max(abs(house(e,u)-z))<1e-10
 u[:,0,0,0]=0
 return u
from scipy.special import ndtr
from scipy.integrate import quad
from numpy.polynomial import Chebyshev
rows=[]
def radial(x,sign,n):
 e=normal(x)
 v=house(e,n)
 assert abs(dot(v,e)[0])<1e-10
 nodes=np.r_[10*np.cos(np.arange(7)*np.pi/6),-8.7,-6.3,-2.1,-.1,.3,1.4,4.6,8.9]
 b,F,H=mix_front(x)
 ys=x+d*b+d*g*sign*F+std*(v+nodes[:,None,None,None]*e)
 c,G,J=mix_front(ys)
 back=x-ys-d*c
 u=ys-x-d*b
 A=H-J+(dot(u,u)-dot(back,back))/(4*d)
 p=Chebyshev.fit(nodes[:7],A[:7],6,domain=[-10,10])
 err=np.max(abs(p(nodes)-A))
 assert err<1e-9
 cuts=[-10]+sorted(z.real for z in p.roots() if abs(z.imag)<1e-8 and -10<z.real<10)+[10]
 def f(r):return -np.expm1(min(0.,p(r)))*np.exp(-r*r/2)/np.sqrt(2*np.pi)
 val=sum(quad(f,l,h,epsabs=1e-14,epsrel=1e-12)[0] for l,h in zip(cuts,cuts[1:]))
 rows.append([val,err,*p.coef])
 return np.log(val)
if __name__=='__main__':exec(code111[code111.index('out=[]'):])
