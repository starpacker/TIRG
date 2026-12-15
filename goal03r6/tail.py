from pair import *
from factor import checked
def calc():
 mats={}
 d=np.load(here6/'pair.npz')
 center=d['center'][2]-d['center'][0]
 for l,r in [(3,4),(4,3),(4,4)]:
  A,B=[np.array([p for p,x in drift(v).items() if len(p)==n and x[1]]) for n,v in [(l,U),(r,V)]]
  f,g=drift(U),drift(V)
  x,y=[[z[tuple(t)][1] for t in row] for row,z in [(A,f),(B,g)]]
  a,b=[np.array(list(map(weights,map(tuple,z)))) for z in (A,B)]
  C=[]
  for ix in np.array_split(A,len(A)//4+1):
   C.append(canon(np.column_stack((np.repeat(ix,len(B),axis=0),np.tile(B,(len(ix),1))))))
  P0=np.concatenate(C)
  v=(np.array(x)[:,None,None]*y_as(y)*(b[None,:,:]-a[:,None,:])*2).reshape(-1,2)
  mats[l,r]=P0,v
 out={}
 for deg in [7,8]:
  code,z=map(np.concatenate,zip(*[val for (l,r),val in mats.items() if l+r==deg]))
  u,inv=np.unique(code,return_inverse=True)
  X=np.stack([np.bincount(inv,weights=w) for w in z.T],axis=1)
  for ix in np.array_split(np.arange(len(u)),len(u)//4000+1):
   pts=u[ix,None]//(128**np.arange(deg))%128
   X[ix]*=np.sqrt(checked(pts)/q[pts].prod(1))[:,None]
  out[str(deg)]=X.T@X
  print('degree',deg,len(u),'norm',np.linalg.norm(X,axis=0),'ratio',np.linalg.norm(X,axis=0)/center,flush=True)
 G=sum(out.values())
 c=np.linalg.solve(G,center)
 print('best ratio',1/np.sqrt(c@center),c/c[0])
 np.savez(here6/'tail.npz',center=center,**out)
def y_as(y):return np.asarray(y)[None,:,None]
if __name__=='__main__':calc()
