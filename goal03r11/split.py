"""Update the tail price by resolving the exchanged momentum."""
from link import *
from math import comb,factorial
from itertools import permutations
from scipy.linalg import eigh
def counts(l):
 # Ordered tuples represented by their first l-1 entries.
 # Missing momentum fixed. Group by bare rate and first j-leg momentum.
 from factor import xyz,rad
 ids=np.r_[0:zero,zero+1:123]
 lut=np.full(13**3,-1,int)
 code=lambda x:(x+6)@np.array([169,13,1])
 lut[code(xyz[ids])]=ids
 hist=np.zeros((1+l//2,13**3,82*l+1,3))
 for a in np.array_split(ids,16):
  p=np.stack(np.meshgrid(a,*([ids]*(l-2)),indexing='ij'),axis=-1).reshape(-1,l-1)
  z=-xyz[p].sum(1);ok=(abs(z)<=3).all(1)
  p=p[ok];i=lut[code(z[ok])]
  v=np.column_stack((p,i))[i>=0]
  f=rad[v];Q=q[v]
  rate=f.sum(1)
  if l==4:
   y=-Q.sum(1)/48;w=0*y
  else:
   y=.02/12*(Q*(rate[:,None]-2*f)).sum(1)
   w=-(Q.sum(1)+r)/12
  raw=np.stack((y*y,2*y*w,w*w),axis=1)*factorial(l)/Q.prod(1)[:,None]
  for j in range(len(hist)):
   k=code(xyz[v[:,:j]].sum(1))
   np.add.at(hist[j],(k,rate),raw)
 print('potential',l,'total polynomial',hist[0].sum((0,1)),flush=True)
 return [(a[a[:,:,0].sum(1)+a[:,:,2].sum(1)>0]) for a in hist]
def loadpotential():
 H={}
 for l in (3,4):
  for j,X in enumerate(counts(l)):H[f'{l}{j}']=X
 np.savez_compressed(here11/'hist.npz',**H)
def Hweights(H,l,m,x,t):
 # Integrate the maximum over momenta of a sum of exponentials.
 # Factor out the lowest rate and use piecewise linear upper interpolation
 # of the remaining convex function on 0..0.25, constant beyond.
 u=np.r_[np.linspace(0,.04,33),np.linspace(.05,.25,21)]
 A=np.zeros((2,len(t)))
 for j in range(min(l,m)+1):
  if (j==m and l-j==1) or (j==l and m-j==1):continue
  h=H[f'{l}{min(j,l-j)}']@np.array([1.,x,x*x])
  assert h.min()>-1e-12
  h=h.clip(0)
  z=comb(m,j)*comb(l,j)
  rate=l*r+np.arange(h.shape[1])
  S=rate[None,:]+t[:,None]
  A[0]+=z*(1/S@H['%d0'%l][0]@np.array([1.,x,x*x]))
  if j==0 or j==m==l:
   A[1]+=z*(1/S@h[0])
   continue
  v=(h@np.exp(-np.outer(rate-9*l-l*r,u))).max(0)
  s=(t+9*l+l*r)
  # integration by parts, including a final constant segment
  E=np.exp(-np.outer(s,u))
  A[1]+=z*(v[0]+((E[:,:-1]-E[:,1:])@(np.diff(v)/np.diff(u)))/s)/s
 return A
def upper(x,low,H,t,d,out=True):
 Z=np.array([x**j for j in range(5)])
 vals={i:np.einsum('i,ijk->jk',Z,low[str(i)]) for i in [5,6]}
 B=vals[5]+vals[6]
 V=2.09+2.514*x-.722*x*x-.08335*x**4
 A=-at(upper.form,x).toarray()
 A[np.diag_indices(len(t))]+=r*r*x*x/4-r/2-1
 A[0,0]+=1+V
 import scipy.linalg as la
 W=la.solve_triangular(la.cholesky(A,lower=True),np.eye(len(t)),lower=True)
 base=W@B@W.T
 def price(G):return eigh(G,eigvals_only=True,subset_by_index=[len(t)-1]*2)[0]
 v=price(base)
 pieces={}
 for l,m in [(4,3),(3,4),(4,4)]:
  J=d==m
  a=Hweights(H,l,m,x,t[J])
  pieces[l,m]=[(W[:,J]*z)@W[:,J].T for z in a]
 res=[v]
 for j in range(2):
  c,e,f=[pieces[p][j] for p in [(4,3),(3,4),(4,4)]]
  res.append(min(price(base+f+(1+z)*c+(1+1/z)*e) for z in [.25,.5,1.,2.,4.]))
 print('x, fifth+sixth, coarse, split',x,*res,flush=True)
 return res
def run():
 loadpotential()
 low=dict(np.load(here11/'link.npz'))
 H=dict(np.load(here11/'hist.npz'))
 G,t,d=form(4)
 upper.form=G
 x=np.array([-4.,-2.,0.,.5,1.,1.5,2.,2.25,2.5,3.,3.5,4.,5.,6.])
 cost=[upper(a,low,H,t,d) for a in x]
 np.savez(here11/'ratio.npz',x=x,price=cost)
if __name__=='__main__':run()
