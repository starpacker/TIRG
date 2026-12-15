"""Duhamel defect lifted onto equal-time correlations BEFORE stationary duality."""
from pathlib import Path
import sys
here=Path(__file__).parent.resolve()
sys.path.insert(0,str(here.parent/'goal03r'))
from closure import *
from collections import Counter
from dual import forces
U=(H[1,0,0],H[1,2,0]);V=(H[1,1,0],)*2
def rate(p):return sum(q[j] for j in p)
def key(t):return tuple(sorted(t))
def opp(p):return tuple(122-j for j in p)
def total(t):return tuple(sum(P[k][j] for k in t) for j in range(3))
def fact(p):return math.prod(math.factorial(t) for t in Counter(p).values())
def fold(p):return len(set(map(tuple,np.sort(act[:,p],axis=1).tolist())))
def corr_matrix(pts,pair,table):
 # Contract at least one new leg into the probe. Keep 0..6, all momenta.
 neg=opp(pair)
 out=[];ii=[];jj=[]
 look={}
 for n,d in table.items():
  c=np.array(list(d));o=c.argsort()
  look[n]=c[o],np.array(list(d.values()))[o]
 for n,k in [(3,3),(4,2),(4,3)]:
  # group by removed momentum i, indices left
  for i in range(123):
   sub=[j for j,p in enumerate(pts) if len(p)==n and i in p]
   if not sub:continue
   e=np.array([pts[j].count(i) for j in sub])
   rem=np.array([list(pts[j][:pts[j].index(i)]+pts[j][pts[j].index(i)+1:]) for j in sub])
   a,w0,_=add(i,k)
   # one or two probe slots contract against distinct positions
   m=n+k-1
   for d in (1,2):
    for h in it.combinations(range(2),d):
     for pos in it.permutations(range(m),d):
      r=np.arange(len(sub));s=np.arange(len(a))
      for u,l in zip(h,pos):
       if l<n-1:r=r[rem[r,l]==pair[u]]
       else:s=s[a[s,l-n+1]==pair[u]]
      if not len(r) or not len(s):continue
      r0=np.repeat(r,len(s));s0=np.tile(s,len(r))
      cols=np.column_stack([rem[r0],a[s0]])[:,[j for j in range(m) if j not in pos]]
      if d==1:cols=np.column_stack((cols,np.full(len(cols),neg[1-h[0]])))
      x=canon(cols);c,z=look[cols.shape[1]]
      o=np.searchsorted(c,x)
      assert np.all(c[o]==x)
      ii.append(z[o].astype('i'));jj.append(np.array(sub,dtype='i')[r0])
      out.append(e[r0]*w0[s0]/math.prod(q[pair[u]] for u in h))
  print('contractions',pair,n,k,sum(map(len,ii)),flush=True)
 return sparse.csr_matrix((np.concatenate(out),(np.concatenate(ii),np.concatenate(jj))),shape=(sum(map(len,table.values())),len(pts)))
def solve_pair(table,Y,pts,idx,A,B,matrices,passive):
 ix,_,_=load(5)
 _,ad,_,_,r=model()
 x,n,_,_=edge(ix);deg=decode(x)
 c=forces()[1];pay=n*math.comb(8,3)*(q[deg]*c[deg]).sum(1)
 if passive:
  act0=ad
  even=np.r_[[len(p)%2==0 for p in ix],np.ones(len(x),bool)]
  ad=lambda v:even*act0(v*even)+(~even)*(-r*v)
  B=B*0
 op=LinearOperator((len(r)-1,)*2,lambda z:-ad(np.r_[0.,z/r[1:]])[1:])
 # matrix exponential with response convolution for reverse OU trial
 slopes=np.array([rate(V),rate(U)])
 unit=np.zeros((len(pts),2));unit[idx[U],0]=unit[idx[V],1]=1
 M=(A+.02*B).T
 E=expm_multiply(M,unit,start=0,stop=.016,num=5)
 J=[]
 for j in range(2):
  D=sparse.bmat([[M,sparse.csr_matrix(unit[:,j,None])],[None,sparse.csr_matrix([[-slopes[j]]])]],format='csr')
  J.append(expm_multiply(D,np.r_[unit[:,0]*0,1.],start=0,stop=.016,num=5)[:,:-1])
 J=np.stack(J,axis=-1)

 for lag in (1,2):
  rho=sum(np.exp(-lag*.004*slopes))
  a=E[2*lag]-rho*E[lag]
  t=J[2*lag]-rho*J[lag]
  b=np.zeros(len(r))
  for pair,y in ((V,a[:,0]),(U,-a[:,1])):
   cross(pts,opp(pair),table,Y,(b,y))
  db=matrices[0]@t[:,0]-matrices[1]@t[:,1]
  if passive:db*=even
  sols=[]
  for rhs in (b,db):
   z,e=gmres(op,rhs[1:],rtol=1e-13,restart=60,maxiter=5)
   assert not e
   z=np.r_[0.,z/r[1:]]
   p=ad(z)+rhs
   assert abs(Y[0 if passive else -1]@rhs-p[0])<1e-14
   sols.append(z)
   print('lag lambda maxdefect',lag,p[0],max(abs(p[1:])),flush=True)
  print('joint primal',lag,Y@(b+db),flush=True)
  case='eq' if passive else 'act'
  np.savez(Path(__file__).resolve().parent/f'cache{case}{lag}.npz',z=sols,t=t,Y=Y[0 if passive else -1]@np.array([b,db]).T,db=db)
  evaluate(idx,table,deg,ix,pay,sols,t)
def evaluate(idx,table,deg,ix,pay,sols,t):
 # exact coefficient in formal monomial algebra, no triangle between sources
 def high(u,j):
  value=0.
  for tri in set(it.combinations(sorted(u),3)):
   k=H.get(total(tri))
   if k is None:continue
   p=list(u)
   for i in tri:p.remove(i)
   p.append(k)
   value-=p.count(k)*t[idx[key(p)],j]/fact(tri)
  return value
 def dynamic_coeff(p):
  values=[]
  for a in set(map(tuple,np.sort(act[:,p],axis=1).tolist())):
   for j,pair in enumerate((V,U)):
    u=list(a)
    for k in opp(pair):
     if k not in u:break
     u.remove(k)
    else:values.append((1-2*j)*high(u,j))
  return sum(values)/fold(p)
 def static_coeff(p):
  v=np.zeros(2)
  for tri in set(it.combinations(sorted(p),3)):
   k=H.get(total(tri))
   if k is None:continue
   u=list(p)
   for i in tri:u.remove(i)
   u.append(k)
   j=table[6][canon(np.array([u]))[0]]
   v-=u.count(k)*np.array([z[j] for z in sols])/(fold(u)*fact(tri))
  return v
 seen=set();arr=[]
 for j in np.argsort(-pay*sols[0][len(ix):]**2)[:25]:
  p=tuple(deg[j])+(zero,zero)
  tag=tuple(sorted(orb(p)))
  if tag in seen:continue
  seen.add(tag)
  w=math.sqrt(fold(p)*fact(p)/math.prod(q[i] for i in p))
  arr.append(w*np.r_[static_coeff(p),dynamic_coeff(p)])
 a=np.array(arr)
 b=a[:,1:].sum(1)
 print('selected 8: original, lift, joint, cosine',np.linalg.norm(a[:,0]),np.linalg.norm(b),np.linalg.norm(a.sum(1)),a[:,0]@b/np.linalg.norm(a[:,0])/np.linalg.norm(b),flush=True)
if __name__=='__main__':
 table,Y=static()
 state=dynamic(4)
 matrices=[corr_matrix(state[0],p,table) for p in (V,U)]
 for passive in (True,False):solve_pair(table,Y,*state,matrices,passive)
