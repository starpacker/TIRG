from factor import *
def model():
 idx,A,B=load(5)
 x,n,r,T=edge(idx)
 R,D,E=[sparse.load_npz(here/('tmp'+c+'.npz')) for c in 'RDE']
 d=np.array(list(map(len,idx)))
 L=len(idx);dim=L+len(x)
 rate=np.r_[[sum(q[i] for i in p) for p in idx],r]
 rate[0]=1
 G=A+.02*B
 TT=T.T.tocsr()
 even=np.flatnonzero(d%2==0)
 Rt=R.T.tocsr()
 S=T[:,even].T.tocsr()
 W=R[:,even].tocsr()
 H=A[even][:,even].tocsr()
 def passive(v):
  a,b=v[:len(even)],v[len(even):]
  return np.r_[H@a+S@b,W@a+D@(E@b)-r*b]
 def active(v):
  a,b=v[:L],v[L:]
  return np.r_[G@a+TT@b,R@a+D@(E@b)-r*b]
 def adj(v):
  a,b=v[:L],v[L:]
  return np.r_[G.T@a+Rt@b,T@a+E.T@(D.T@b)-r*b]
 ii=np.r_[even,np.arange(L,dim)]
 def solve():
  rr=rate[ii][1:]
  p=np.zeros(len(rr)+1);p[0]=1
  op=sparse.linalg.LinearOperator((len(rr),len(rr)),lambda y:-passive(np.r_[0.,y])[1:]/rr)
  y,info=gmres(op,passive(p)[1:]/rr,rtol=2e-12,maxiter=30)
  assert not info
  p[1:]=y
  print('stationary defect',np.max(abs(passive(p))),flush=True)
  v=np.zeros(dim);v[ii]=p
  return v
 obs=[idx[orb((i,122-i))] for i in [H0[1,j,0] for j in range(3)]]
 return active,adj,solve,obs,rate
H0=H
if __name__=='__main__':
 f,ad,solve,obs,r=model()
 x=solve()
 np.save(here/'tmpx.npy',x)
 print('passive',x[obs]+1/q[[H[1,j,0] for j in range(3)]],flush=True)
 z=np.random.default_rng(267)
 a=z.normal(size=len(x));b=z.normal(size=len(x))
 print('transpose',a@f(b)-ad(a)@b,flush=True)
 for steps,order in [(16,17),(32,16)]:
  v=x.copy()
  for j in range(steps):
   u=v
   for k in range(1,order+1):
    u=f(u)*(.064/steps/k)
    v=v+u
   if j+1==steps*3//4:start=v[obs]
  print(steps,order,v[obs]-start,np.max(abs(u)),flush=True)
