"""Compute price of the static degree-eight term using 264's unsymmetrized majorant."""
from closure import *
from collections import Counter
from dual import forces
def audit():
 table,Y=static()
 pts,idx,A,B=dynamic(4)
 U=(H[1,0,0],H[1,2,0]);V=(H[1,1,0],)*2
 unit=np.zeros((len(pts),2));unit[idx[U],0]=unit[idx[V],1]=1
 adjT=expm_multiply((A+.02*B).T,unit,start=0,stop=.016,num=5)
 _,ad,_,_,r=model()
 ix,_,_=load(5)
 x,n,_,_=edge(ix);deg=decode(x)
 c=forces()[1]
 pay=n*math.comb(8,3)*(q[deg]*c[deg]).sum(1)
 op=LinearOperator((len(r)-1,)*2,lambda z:-ad(np.r_[0.,z/r[1:]])[1:])
 for l in [1,2]:
  rho=sum(math.exp(-.004*l*sum(q[k] for k in pair)) for pair in (U,V))
  a=adjT[2*l]-rho*adjT[l]
  b=np.zeros(len(r))
  for pair,wgt in ((V,a[:,0]),(U,-a[:,1])):
   cross(pts,tuple(122-j for j in pair),table,Y,(b,wgt))
  z,e=gmres(op,b[1:],rtol=1e-13,restart=60,maxiter=5)
  assert e==0
  z=np.r_[0.,z/r[1:]]
  p=ad(z)+b
  print('lag, lambda, primal, max defect',.004*l,p[0],Y[-1]@b,max(abs(p[1:])))
  assert abs(Y[-1]@b-p[0])<1e-14
  cost=math.sqrt(pay@(z[len(ix):]**2))
  print('unit envelope, ratio',cost,cost/abs(p[0]))
  # A lower bound for the EXACT degree 8 residual via one orbit per selected parent.
  # Parent expansion coefficient per momentum monomial is orbit-normalized.
  def size(p):return len(set(tuple(row) for row in np.sort(act[:,p],axis=1).tolist()))
  def coeff(t):
   d=0.
   for sub in it.combinations(range(8),3):
    h=tuple(sum(P[t[k]][j] for k in sub) for j in range(3))
    if h not in H:continue
    other=tuple(t[k] for k in range(8) if k not in sub)
    u=other+(H[h],)
    k=canon(np.array([u]))[0]
    d-=z[table[6][k]]/size(u)*math.prod(math.factorial(j) for j in Counter(u).values())/6
   # unordered subsets of labelled target positions count ordered insertions after multiplying 3!
   return d*6/math.prod(math.factorial(j) for j in Counter(t).values())
  def direct(t):
   # independent grouping by input multiset, ordered drift insertions
   d=0.
   for tri in set(it.combinations(sorted(t),3)):
    k=H.get(tuple(map(sum,zip(*(P[j] for j in tri)))))
    if k is None:continue
    u=list(t)
    for j in tri:u.remove(j)
    u.append(k)
    o=orb(tuple(u))
    code=canon(np.array([o]))[0]
    d-=len(set(it.permutations(tri)))*u.count(k)*z[table[6][code]]/(6*size(u))
   return d
  seen=set();total=0.
  for j in np.argsort(-pay*z[len(ix):]**2)[:25]:
   t=tuple(deg[j])+(zero,zero)
   key=canon(np.array([t]))[0]
   if key in seen:continue
   seen.add(key)
   assert math.isclose(direct(t),coeff(t),rel_tol=2e-12,abs_tol=1e-20)
   total+=size(t)*coeff(t)**2*math.prod(math.factorial(j) for j in Counter(t).values())/math.prod(q[i] for i in t)
  assert math.sqrt(total)>1.30*abs(p[0])
  print('selected degree-eight norm, ratio',math.sqrt(total),math.sqrt(total)/abs(p[0]))
if __name__=='__main__':audit()
