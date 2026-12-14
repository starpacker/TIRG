import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
here=Path(__file__).resolve().parent
s=(here.parent/'research139/run.py').read_text().split("if __name__")[0]
exec(s)
print(len(paths),freq.shape,[(z.shape,u.shape) for _,(x,z,u,*_),_,_ in paths])
def shift(j):
 return 2.28/2.68*(1-.99732**j)
def film_path(i):
 _,(X,Z,U,film,_),flip,drive=paths[i//4]
 j=i%4
 start=X[j:j+1]
 edged=generate(start,Z[:64,j:j+1],U[:64,j],drive[j])
 count=0
 state=start;endpoint=start
 out=[]
 for k,(take,y) in enumerate(edged):
  if take:
   count+=1
   state=y
   y=y.copy()
   y[:,0,0,0]-=np.sign(drive[j])*shift(count)
   endpoint=y
  out.append((take,y))
  if k+1 in frames:
   assert np.max(abs(state[(slice(None),*ix)]-film[j,frames.index(k+1)]))<1e-9
 ext=out+generate(endpoint,Z[64:,j:j+1],U[64:,j],0.)
 return reverse(start,ext) if flip[j] else (start,ext)
def part(start,endpoints,count):
 # subset lattice, rows ordered by binary label
 delta=np.diff(np.concatenate([start]+endpoints),axis=0)
 l=len(delta)
 m=1<<l
 j=np.arange(m)
 bits=(j[:,None]>>np.arange(l))&1
 X=start+np.einsum('ij,jklm->iklm',bits,delta)
 ns=count+bits.sum(1)
 out=[]
 for sign in [0,1,-1]:
  x=X.copy()
  x[:,0,0,0]+=sign*shift(ns)
  b,F,H=mix_front(x)
  mu=x+d*b
  act=mu+sign*g*d*F
  mat=np.full((l,m),-np.inf)
  for r in range(l):
   lo=j[bits[:,r]==0]
   hi=lo+(1<<r)
   u=x[hi]-mu[lo]
   v=x[lo]-mu[hi]
   w=x[hi]-act[lo]
   mat[r,hi]=np.minimum(0,H[lo]-H[hi]+(dot(u,u)-dot(v,v))/(4*d))-dot(w,w)/(4*d)
  val=np.full(m,-np.inf)
  val[0]=0
  for k in range(1,l+1):
   ids=j[bits.sum(1)==k]
   val[ids]=logsumexp(mat[:,ids]+val[ids[None,:]^(1<<np.arange(l)[:,None])],axis=0)
  if l<=4:
   from itertools import permutations
   direct=[]
   for perm in permutations(range(l)):
    idx=0;v=0
    for a in perm:
     idx+=1<<a
     v+=mat[a,idx]
    direct.append(v)
   assert abs(logsumexp(direct)-val[-1])<1e-10
  out.append(val[-1])
 return np.array(out[1:])-out[0]
def evaluate(start,edges,width):
 count=0
 total=np.zeros(2)
 pos=0
 while pos<64:
  take,y=edges[pos]
  if not take:
   logs=[]
   for sign in [0,1,-1]:
    x=start.copy()
    x[:,0,0,0]+=sign*shift(count)
    logs.append(radial(x,sign,y))
   total+=np.array(logs[1:])-logs[0]
   pos+=1
   continue
  end=pos+1
  while end<64 and end%width and end not in frames and edges[end][0]:end+=1
  seq=[item for flag,item in edges[pos:end]]
  total+=part(start,seq,count)
  count+=len(seq)
  start=seq[-1]
  pos=end
 return [*total,np.logaddexp(*total)-np.log(2)]
def work(i):
 path=film_path(i)
 ans=[]
 for width in [1,2,4,8]:
  x=evaluate(*path,width)
  y=evaluate(*reverse(*path),width)
  u=x[-1]-y[-1]
  ans.append([i,width,*x,*y,u,u*np.tanh(u/2)])
  print(i,width,u,flush=True)
 np.savetxt(here/f'film{i}.txt',ans)
 np.savetxt(here/f'radial{i}.txt',rows)
 rows.clear()
if __name__=='__main__':
 import sys
 for i in map(int,sys.argv[1:]):work(i)
