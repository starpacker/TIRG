"""Independent conditional high-mode application, including the omitted sixth level."""
from conditional import *
from factor import load,edge,canon,xyz,rad,drive
from dual import weights
from edge import decode
from itertools import combinations
from scipy.sparse.linalg import LinearOperator
def build():
 ix,A,B=load(5)
 codes,n,rate,T=edge(ix)
 pts=decode(codes)
 base=[p for p in ix if zero not in p]
 ind=np.array([ix[p] for p in base])
 j=np.flatnonzero((pts!=zero).all(1))
 R,D,E=[sparse.load_npz(root/'research267'/('tmp'+c+'.npz')) for c in 'RDE']
 G=(A+.02*B)[ind][:,ind].tocsr();T=T[j][:,ind].tocsr()
 R=R[j][:,ind].tocsr();D=D[j];E=E[:,j].tocsr()
 a=len(ind);u=rate[j]
 def state(z):
  x,y=z[:a],z[a:]
  return np.r_[G@x+T.T@y,R@x+D@(E@y)-u*y]
 def adj(z):
  x,y=z[:a],z[a:]
  return np.r_[G.T@x+R.T@y,T@x+E.T@(D.T@y)-u*y]
 M=np.sqrt(np.r_[weights(ix)[1][ind],n[j]])
 rates=np.r_[[sum(q[i] for i in p) for p in base],u]
 N=len(M)
 print('rows',a,len(j),flush=True)
 def symmetric(z):return .5*(state(M*z)/M+adj(z/M)*M)
 idx={p:i for i,p in enumerate(base)}
 look={}
 for l in [0,2,3,4,5]:
  p=np.array([p for p in base if len(p)==l],int)
  code=np.concatenate([canon(b) for b in np.array_split(p,1+len(p)//3000)])
  o=np.argsort(code)
  look[l]=code[o],np.array([idx[tuple(z)] for z in p])[o]
 def mapto(p):
  c=canon(p);codes,ids=look[p.shape[1]]
  v=np.searchsorted(codes,c)
  assert np.array_equal(codes[v],c)
  return ids[v]
 diag=np.zeros((N,2));diag[:,0]=.01*r*drive
 I=[];J=[];W=[]
 for l in range(2,7):
  p=pts[j] if l==6 else np.array([p for p in base if len(p)==l])
  ids=a+np.arange(len(j)) if l==6 else np.array([idx[tuple(z)] for z in p])
  for chunk in np.array_split(np.arange(len(p)),1+len(p)//4000):
   z=p[chunk];ixz=ids[chunk]
   diag[ixz,0]+=.02*r*(rad[z]/q[z]).sum(1)
   diag[ixz,1]-=.5*((q[z]+r)/q[z]).sum(1)
   def put(keep,t,w):
    if len(keep)==0:return
    i=ixz[keep];j0=mapto(t)
    I.append(i);J.append(j0)
    W.append(w*(M[j0]/M[i])[:,None])
   for pair in combinations(range(l),2):
    b=z[:,pair];rest=np.delete(z,pair,1)
    pos=xyz[b].sum(1);K=9*(pos*pos).sum(1)
    a0=np.flatnonzero(K==0)
    if a0.size:
     v=b[a0,0]
     put(a0,rest[a0],np.stack((.02*r*rad[v],-.5*(q[v]+r)),axis=1)/q[v,None]**2)
    hit=np.flatnonzero((K>0)&(K<=81))
    if hit.size:
     new=np.array([H[tuple(t)] for t in pos[hit]])
     c=-.5*(rad[b[hit]].sum(1)+K[hit]+4*r)/q[b[hit]].prod(1)
     put(hit,np.column_stack((rest[hit],new)),np.column_stack((c,0*c)))
   for tri in combinations(range(l),3):
    b=z[:,tri]
    hit=np.flatnonzero((xyz[b].sum(1)==0).all(1))
    if hit.size:
     c=-.5*(rad[b[hit]].sum(1)+4*r)/q[b[hit]].prod(1)
     put(hit,np.delete(z[hit],tri,1),np.column_stack((c,0*c)))
 row=np.concatenate(I);col=np.concatenate(J);val=np.concatenate(W)
 def matrix(j):
  A=sparse.csr_matrix((val[:,j],(row,col)),shape=(N,N))
  A.eliminate_zeros()
  return A+A.T+sparse.diags(diag[:,j])
 L=matrix(0);K=matrix(1)
 def apply(x,z):
  h4=x**4-6*x*x/r+3/r**2
  return symmetric(z)+x*(L@z)+(x*x-1/r)*(K@z)-(r*h4/12)*z
 return apply,rates,a
from factor import H
def run():
 act,t,a=build()
 G,T,_=form(5)
 print('rate check',abs(T-t[:a]).max(),flush=True)
 v=np.sin(np.arange(a))
 for x in (-2.,0.,1.5):
  w=act(x,np.r_[v,np.zeros(len(t)-a)])[:a]
  delta=abs(w-at(G,x)@v).max()
  print('overlap',x,delta,flush=True)
  assert delta<1e-8
 scale=1/np.sqrt(t[1:])
 for x in [-2.,0.,.5,1.,1.5,2.,2.25,2.5,3.,3.5,4.,5.]:
  qx=r*r*x*x/4-r/2
  def op(z):return scale*((qx-1)*scale*z-act(x,np.r_[0.,scale*z])[1:])
  b=act(x,np.eye(1,len(t))[0])
  u,info=cg(LinearOperator((len(scale),)*2,op),scale*b[1:],rtol=1e-8,maxiter=60)
  assert not info
  val=b[0]-qx+u@(scale*b[1:])
  upper=2.09+2.514*x-.722*x*x-.08335*x**4
  print('x Schur margin',x,val,upper-val,flush=True)
if __name__=='__main__':run()
