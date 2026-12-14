import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
root=Path(__file__).resolve().parents[1]
ss=(root/'research024/transfer.py').read_text().split('if __name__')[0]
exec(ss.replace("ctx=runpy.run_path(str(root/'research020/reflect.py'))","exec((root/'research220/run.py').read_text().split('records=[]')[0])"))
here=root/'research245'
from math import comb
def make(x,prop,t,h=.05):
 idx=np.r_[0,np.where(t)[0]+1]
 acc=x[idx]
 def grid(c):
  if abs(c)>3:return np.array([0.])
  return h*np.arange(np.ceil((-3-c)/h),np.floor((3-c)/h)+1)
 grids=list(map(grid,zero(acc)))
 u,_,_=mix_front(x[:-1])
 proposals=x[:-1]+d*u+prop
 rej=proposals[~t]
 offsets=(proposals-x[:-1])[~t]
 pairs=[]
 cuts=[0,48,52,56,60,64,112]
 for start,end in zip(cuts,cuts[1:]):
  I=t[:start].sum();J=start-I
  n=t[start:end].sum();m=end-start-n
  for i in range(I,I+n+1):
   for j in range(J,J+m):pairs.append((i,j))
 entries=[(i,-1) for i in range(len(acc)-1)]+pairs
 def dest(i,j):
  if j<0:return acc[i+1]
  y=acc[i]+offsets[j]
  y[0,0,0]=rej[j,0,0,0]
  return y
 X=np.stack([acc[i] for i,j in entries])
 Y=np.stack([dest(i,j) for i,j in entries])
 f=edge(X,Y);r=edge(Y,X)
 K={}
 for row,(i,j) in enumerate(entries):
  a=grids[i][:,None]
  b=(grids[i+1] if j<0 else grid(zero(rej)[j]))[None,:]
  l,s,L,H=ev(f,row,a,b)
  p,v,V,G=ev(r,row,b,a)
  if i==0:initial=-H[:,0]
  A=np.minimum(0,H-G+p-l)
  if j>=0:
   with np.errstate(divide='ignore'):A=np.log(-np.expm1(A))
   v,V=s,L
  ref=l+A
  # accepted edge index within windows determines active directions
  pos=idx[i+1]-1 if j<0 else np.where(~t)[0][j]
  mat=np.array([ref+(sgn*z-M if act else 0) for z,M,act in [(s,L,pos<64),(v,V,pos>=48)] for sgn in (1,-1)])
  off=np.max(mat,axis=(1,2))
  off[~np.isfinite(off)]=0
  W=np.exp(mat-off[:,None,None])
  K[i,j]=(W if j<0 else W.sum(2),off)
 return K,initial

def push(state,edge):
 w,m=state
 Q,off=edge
 y=(w[:,None,:]@Q)[:,0,:] if Q.ndim==3 else w*Q
 den=y.sum(1)
 with np.errstate(divide='ignore'):return y/np.where(den>0,den,1)[:,None],m+off+np.log(den)
def merge(a,b):
 if a is None:return b
 if b is None:return a
 M=np.logaddexp(a[1],b[1])
 c=np.where(np.isfinite(M),M,0)
 return a[0]*np.exp(a[1]-c)[:,None]+b[0]*np.exp(b[1]-c)[:,None],M
def dyn(data,t,width,enum=False):
 K,z=data
 m=logsumexp(z)
 st=np.broadcast_to(np.exp(z-m),(4,len(z))),np.full(4,m)
 cuts=sorted(set([0,48,52,56,60,64,112]+list(range(0,112,width))))
 count=1
 for start,end in zip(cuts,cuts[1:]):
  I=t[:start].sum();J=start-I
  n=t[start:end].sum();m=end-start-n
  count*=comb(n+m,m)
  dp={(0,0):st}
  for i in range(n+1):
   for j in range(m+1):
    if i+j:
     a=push(dp[i-1,j],K[I+i-1,-1]) if i else None
     b=push(dp[i,j-1],K[I+i,J+j-1]) if j else None
     dp[i,j]=merge(a,b)
  if enum and n+m<=8:
   from itertools import combinations
   total=None
   for subset in combinations(range(n+m),m):
    i=j=0;tmp=st
    for u in range(n+m):
     tmp=push(tmp,K[I+i,J+j if u in subset else -1])
     if u in subset:j+=1
     else:i+=1
    total=merge(total,tmp)
   assert np.allclose(total[1],dp[n,m][1],rtol=0,atol=1e-8)
  st=dp[n,m]
 z=st[1]
 delta=logsumexp(z[:2])-logsumexp(z[2:])
 return count,delta,delta*np.tanh(delta/2),*z
if __name__=='__main__':
 for k,path in enumerate(paths):
  X,Z,U,film,S=path
  states,prop,flags=get(X,Z,U)
  data=collect(path)
  for i in range(4):
   t=flags[:,i]
   mats=make(states[:,i],prop[:,i],t)
   rows=[dyn(mats,t,w,w==8) for w in (1,4,8,16,48)]
   expected=solve(data,i,.05,3,'full')
   assert abs(np.tanh(rows[0][1]/2)-expected)<1e-8
   np.savetxt(here/f'film{4*k+i}.txt',rows)
   print(4*k+i,rows[-1][:3],flush=True)
