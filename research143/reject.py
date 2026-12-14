from run import *
from numpy.polynomial.chebyshev import chebfit,chebval2d,cheb2poly
def calc(x,n):
 e=normal(x)
 v=house(e,n)
 U=np.r_[np.cos(np.arange(19)*np.pi/18),.455,-.39]
 T=np.r_[np.cos(np.arange(7)*np.pi/6),0.013,-.69]
 X=x*(1+.01*U[:,None,None,None])
 b,F,H=mix_front(X)
 J=[]
 for t in T:
  y=X+d*b+std*(v+1000*t*e)
  c,G,H1=mix_front(y)
  A=H-H1+(dot(y-X-d*b,y-X-d*b)-dot(X-y-d*c,X-y-d*c))/(4*d)
  J.append(A)
 J=np.array(J)
 V=chebfit(T[:7],J[:7,:19],6)
 C=chebfit(U[:19],V.T,18)
 a,b=np.meshgrid(U,T)
 err=np.max(abs(J-chebval2d(a,b,C)))
 assert err<1e-6
 return np.array([cheb2poly(r) for r in C]),err
out=[]
for i in range(8):
 f=np.load(here/f'path{i}.npz')
 x=f['x']
 for t,y in zip(f['flags'],f['items'][:,None]):
  if t:x=y
  else:out.append(calc(x,y))
 print(i,len(out),flush=True)
np.savez(here/'poly.npz',co=[c for c,e in out],err=[e for c,e in out])
