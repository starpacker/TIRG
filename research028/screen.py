import numpy as np,sys,time
from pathlib import Path
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research027'))
from survey import movie
from math import comb
def basis(width):
 r=np.arange(round(6/width))*width-3
 return np.stack([np.array([sum(comb(k,j)*r**(k-j)*width**j*comb(i,j)/comb(6,j) for j in range(min(k,i)+1)) for k in range(7)]).T for i in range(7)],axis=1)
def trial(i,n=10):
 z=movie(i);N=120;D=8;h=.05;d=2*D+1
 grid,wt=np.polynomial.legendre.leggauss(n)
 x=-3+h*(np.arange(N)[:,None]+.5+.5*grid)
 p=np.polynomial.polynomial.polyval
 I,J=np.where(abs(np.subtract.outer(np.arange(N),np.arange(N)))<=D)
 # pairs grouped by input cell
 xx=x[I,:,None];yy=x[J,None,:]
 w=wt*h/2
 base=basis(h)
 assert base.shape==(N,7,7)
 mass=np.zeros((2,4))
 W=np.broadcast_to(w*np.exp(-p(x,z['H'][0]))/np.exp(-z['H'][0,0]),(2,4,N,n)).copy()
 take=z['take']
 stats=[]
 for j,(a,l,s,t,v,flag) in enumerate(zip(*[z[k] for k in ['A','L','S','T','V','take']])):
  # scaled proposal; omit a known common constant per step
  l=l.copy();l[0,0]=0
  block=(base@a)[I]@base[J].transpose(0,2,1)
  lo=block.min((1,2))-1e-9;hi=block.max((1,2))+1e-9
  def evalpoly(c):
   return (p(x,c[:,0])[I,:,None]+p(x,np.r_[0,c[0,1:]])[J,None,:]
           +p(x,np.r_[0,c[1:,1]])[I,:,None]*yy
           +xx*p(x,np.r_[0,0,c[1,2:]])[J,None,:])
  assert all(not c[2:,2:].any() for c in [a,l,s,t])
  A=evalpoly(a);L=evalpoly(l)
  if flag:
   cross=(lo<0)&(hi>0)
   slope=np.where(hi<=0,1.,0.)
   slope[cross]=-lo[cross]/(hi[cross]-lo[cross])
   gap=np.where(cross,slope*hi,0.)
   L+=slope[:,None,None]*A
   stats.append((j,cross.sum(),gap.max()))
  else:
   assert hi.max()<-.00099
   L+=np.log(-np.expm1(A))
   gap=np.zeros_like(lo)
  out=np.empty_like(W)
  for direction in range(2):
   on=j<64 if not direction else j>=48
   if on:
    reverse=direction and flag
    u=t if reverse else s
    sc=evalpoly(u)
   for sign in range(2):
    k=2*direction+sign
    mat=np.exp(L+(1-2*sign)*sc-v[int(reverse)]) if on else np.exp(L)
    for side in (0,1):
     if flag:
      vec=np.einsum('ij,ijk->ik',W[side,k,I],mat)
      if side==0:vec*=np.exp(-gap[:,None])
      new=np.zeros((N,n))
      np.add.at(new,J,vec)
      if side:new+=np.exp(-34)*W[side,k].sum()
      new*=w
     else:
      vec=mat@w
      new=np.zeros((N,n))
      np.add.at(new,I,vec)
      if side:new+=6*np.exp(-34)
      new*=W[side,k]
     c=new.sum()
     mass[side,k]+=np.log(c)
     out[side,k]=new/c
  W=out
  if j%20==0:print('progress',i,j,round(time.time()-start,1),flush=True)
 diff=logsumexp(mass[:,:2],axis=1)-logsumexp(mass[::-1,2:],axis=1)
 print('result',i,n,mass.tolist(),np.tanh(diff/2).tolist(),sum(y>0 for _,y,_ in stats),flush=True)
if __name__=='__main__':
 start=time.time()
 for i in map(int,sys.argv[2:]):trial(i,int(sys.argv[1]))
