from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research067'))
from base import *
from math import comb
def vcoeff(a):
 c=np.zeros((7,7),dtype=object)
 for (i,j),v in np.ndenumerate(a):
  if v:
   for k in range(j+1):c[i+j-k,k]+=v*comb(j,k)
 return c
def factor(z,j,rev,x,h):
 b,c=coeff(z,j,rev)
 def high(c):
  v=np.array(c,float)
  return np.polynomial.polynomial.polyval(x,v)+h/2*np.polynomial.polynomial.polyval(abs(x)+h/2,abs(v[1:])*np.arange(1,len(v)))+1e-9
 def both(c):return np.maximum(high(c),high(-c))
 S=vcoeff(z['S'][j].T if rev else z['S'][j])
 T=vcoeff(z['T'][j].T if rev else z['T'][j])
 # active slope measured at all x over the domain, envelope in v by absolute value
 sc=np.maximum(both(S[:,0]),both(T[:,0]))
 mu=np.polynomial.polynomial.polyval(x,np.array(b,float)/500)
 return high(c)+sc+.000002,mu
def run(i,h=.025):
 z=load(i)
 take=np.load(root/'research027'/('movie%d.npz'%i))['take']
 n=round(20/h)
 x=(np.arange(n)+.5)*h-10
 radius=round(1.2/h)
 idx=np.arange(-radius,radius+1)
 dif=h*idx[None,:]
 def sweep(rev):
  w=np.ones(n)
  out=[w]
  for j in (range(112) if rev==0 else range(111,-1,-1)):
   a,m=factor(z,j,take[j] and not rev,x,h)
   v=np.maximum(0,abs(x[:,None]-m[:,None]+dif)-h*1.01)
   # integrate over target by midpoint supremum
   mat=np.exp(-250*v*v+4*(abs(dif)+h))
   if not take[j]:
    A=vcoeff(z['A'][j])
    c=np.abs(np.array(A,float))
    coeff=np.polynomial.polynomial.polyval(abs(x)+h/2,c).T
    bound=(coeff@((abs(dif)+h)**np.arange(7)[:,None]))
    mat*=np.minimum(1,bound)
    w=(16*h*mat.sum(1)+1e-80)*w*np.exp(a)
   else:
    win=np.lib.stride_tricks.sliding_window_view(np.pad(w,radius),len(idx))
    w=(16*h*(mat*win).sum(1)+1e-80*w.max())*np.exp(a)
   out.append(w)
  return np.array(out if rev==0 else out[::-1])
 left=sweep(0)
 right=sweep(1)
 y=abs(x)-h/2
 # h >= .041y^4+.5y^2 -2|y| except final pure quartic
 upper=np.exp(-.041*y**4+2*(y+h))
 out=[]
 for R in [4,4.5,5,5.5,6,6.5,7,8,9]:
  out.append(np.log(h*np.sum((left*right*upper)[:,y>=R-1e-10])))
 print(i,out,flush=True)
if __name__=='__main__':
 for i in range(8):run(i)
