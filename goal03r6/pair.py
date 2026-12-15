"""Independent one-insertion formula, combining both directions before projection."""
from lift import *
from report import rows
import mom
U=tuple(sorted(legs[:2]));V=tuple(sorted(legs[2:]))
rate=lambda p:sum(q[list(p)])
def weights(p):
 def integ(q0):
  x=rate(p)-q0
  h=np.array([.004,.008])
  return np.exp(-h*q0)*(-np.expm1(-h*x)/x if x else h)
 return integ(rate(U))*integ(rate(V))
def drift(p):
 old=mom.orb
 try:
  mom.orb=lambda t:tuple(sorted(t))
  d=mom.row(p,4)
 finally:mom.orb=old
 return {k:np.array([a,a+.02*b]) for k,(a,b) in d.items()}
def solve():
 table,Y=static()
 lookup={}
 for k,d in table.items():
  t=np.array(list(d));s=t.argsort()
  lookup[k]=t[s],np.array(list(d.values()))[s]
 Z=np.zeros((len(Y.T),2,2))
 def store(z,c):
  for ix in np.array_split(np.arange(len(z)),1+len(z)//5000):
   codes=canon(z[ix])
   lut,pos=lookup[z.shape[1]]
   where=np.searchsorted(lut,codes)
   assert np.array_equal(lut[where],codes)
   np.add.at(Z,pos[where],c[ix])
 D,F=drift(U),drift(V)
 for a,b,sgn in [(U,F,1),(V,D,-1)]:
  for z,x in b.items():
   val=2*sgn*(x+(rate(V if sgn==1 else U) if z==(V if sgn==1 else U) else 0))[:,None]*weights(z)
   if not np.any(val):continue
   for j,i in enumerate(a):
    if 122-i not in z:continue
    p=list(z);count=p.count(122-i);p.remove(122-i)
    # insert the other leg with all remaining contractions
    p1=tuple(p)+(a[1-j],)
    store(np.array([p1]),(count*val)[None,:,:])
    if 122-a[1-j] in p:
     count*=p.count(122-a[1-j]);p.remove(122-a[1-j])
     store(np.array([p],int),(count*val/q[a[1-j]])[None,:,:])
 def terms(d,a,l):
  p=[z for z in d if len(z)==l and np.any(d[z])]
  x=np.array([d[z] for z in p])
  h=np.array([weights(z) for z in p])
  y=(x+np.array([rate(a) if z==a else 0 for z in p])[:,None])[:,:,None]*h[:,None,:]
  return np.array(p),x,y
 tails={};norms=defaultdict(lambda:np.zeros(2))
 for l,r in it.product(range(1,5),repeat=2):
  A,x,y=terms(D,U,l);B,u,v=terms(F,V,r)
  print('pair',l,r,len(A),len(B),flush=True)
  def price(i,j):return 2*(x[i,:,None]*v[j]-u[j,:,None]*y[i])
  if l+r<=6:
   i,j=np.indices((len(A),len(B))).reshape(2,-1)
   store(np.column_stack((A[i],B[j])),price(i,j))
  else:
   # Cauchy before symmetrizing the no-contraction output; retain signed cancellation
   def norm(p):
    return np.array([math.prod(math.factorial(t) for t in Counter(z).values())/np.prod(q[z]) for z in p])
   a,b=norm(A),norm(B)
   mat=np.zeros((2,2));single=np.zeros((2,2))
   for i in range(0,len(A),128):
    ids=np.arange(i,min(i+128,len(A)))
    val=price(ids[:,None],np.arange(len(B)))[:,:,1]
    raw=2*x[ids,1,None,None]*v[None,:,1,:]
    factor=(a[ids,None]*b)*math.comb(l+r,l)
    mat+=np.einsum('ij,ijk,ijl->kl',factor,val,val)
    single+=np.einsum('ij,ijk,ijl->kl',factor,raw,raw)
   tails[str(l)+str(r)]=mat
   print('high cost',np.sqrt(mat.diagonal()),'one term',np.sqrt(single.diagonal()),flush=True)
  for k in range(1,min(l,r)+1):
   for ia in it.combinations(range(l),k):
    ca=A[:,ia]@(128**np.arange(k))
    for ib in it.permutations(range(r),k):
     cb=(122-B[:,ib])@(128**np.arange(k))
     s=cb.argsort()
     lo,hi=[np.searchsorted(cb[s],ca,side=side) for side in ('left','right')]
     if not np.any(hi-lo):continue
     i=np.repeat(np.arange(len(A)),hi-lo)
     j=s[np.arange(len(i))+np.repeat(lo-np.r_[0,np.cumsum(hi-lo)[:-1]],hi-lo)]
     z=np.column_stack((np.delete(A[i],ia,axis=1),np.delete(B[j],ib,axis=1)))
     store(z,price(i,j)/q[A[i][:,ia]].prod(1)[:,None,None])
 a=np.array([Y[i]@Z[:,int(i!=0)] for i in range(3)])
 print('direct',a,flush=True)
 full=np.load(here6/'channels.npy').sum(0)+np.load(here6/'uncontracted.npy').sum(0)
 b=np.stack([w@full/2 for name,w in rows() if name in ['W1','W2']],axis=1)
 print('difference',a-b)
 assert abs((a-b)[[0,2]]).max()<1e-14
 np.savez_compressed(here6/'pair.npz',source=Z,center=a,**tails)
if __name__=='__main__':solve()
