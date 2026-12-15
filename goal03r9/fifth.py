"""Apply the separated ladder without forming its tensor-product matrix."""
from energy import *
from edge import decode
from scipy.sparse.linalg import LinearOperator
def blocks(k=5):
 idx,A,B=load(5);G=A+.02*B
 high=[p for p in idx if zero not in p and len(p)<=k]
 ix={p:i for i,p in enumerate(high)}
 v0=np.array([idx[p] for p in high])
 x,n,r,T=edge(idx)
 pts=decode(x)
 i6=np.flatnonzero((pts==zero).sum(1)==1)
 back={orb(tuple(pts[i])):j for j,i in enumerate(i6)}
 v1=[orb(p+(zero,)) for p in high]
 j1=np.array([idx[p] if p in idx else len(idx)+back[p] for p in v1])
 R,D,E=[sparse.load_npz(root/'research267'/('tmp'+c+'.npz')) for c in 'RDE']
 L=sparse.bmat([[G,T[i6].T],[R[i6],D[i6]@E[:,i6]-sparse.diags(r[i6])]],format='csr')
 C0=L[v0][:,v0];C1=L[v0][:,j1]
 rows=[];cols=[];a=[]
 for j,p in enumerate(high):
  rows.append(j);cols.append(j);a.append(-.5*len(p))
  for h,i in enumerate(p):
   for l in range(h+1,len(p)):
    if i+p[l]!=122:continue
    z=orb(p[:h]+p[h+1:l]+p[l+1:])
    rows.append(j);cols.append(ix[z]);a.append(-1/q[i])
 C2=sparse.csr_matrix((a,(rows,cols)),shape=C0.shape)
 Q=q[zero]
 R0=L[j1][:,v0]-C1/Q
 R1=L[j1][:,j1]-C0-2*C2/Q
 R1.data[abs(R1.data)<1e-10]=0
 R1.eliminate_zeros()
 t=np.array([sum(q[i] for i in p) for p in high])
 deg=np.array(list(map(len,high)))
 m=weights(ix)[1]
 s=sparse.diags(1/np.sqrt(m));r=sparse.diags(np.sqrt(m))
 print('high blocks',len(high),[a.nnz for a in [C0,C1,C2,R0,R1]],flush=True)
 return [(s@a@r).tocsr() for a in (C0,C1,C2,R0,R1)],t,deg
def ladder(parts,N):
 blocks,t,d=parts;n=N+5
 Q=q[zero]
 D=np.diag(np.sqrt(np.arange(1,n)*Q),-1)
 x=(D+D.T)/Q
 I=np.eye(n)
 E=sparse.eye(len(d),format='csr')
 z=N+1
 matrices=[]
 for p,G in zip([I,x,x@x-I/Q,D,D@x,-D@(x@x@x-3*x/Q)/6+D@D],blocks+[E]):
  if np.array_equal(p,p.T):
   G=(G+G.T)*.5
   matrices.append((p[:z,:z].copy(),G.tocsr()))
  else:
   matrices.extend([(p[:z,:z].copy(),G*.5),(p[:z,:z].T.copy(),G.T.tocsr()*.5)])
 def apply(v):
  a=v.reshape(z,-1)
  out=np.zeros_like(a)
  for m,B in matrices:out+=m@(B@a.T).T
  return out.ravel()
 r=np.arange(z)[:,None]
 return apply,(t+r*Q).ravel(),(d+r).ravel()
def run():
 from tower import form
 a,t,d=ladder(blocks(4),6)
 mat,n,rate,_,_=form(4,6)
 v=np.cos(np.arange(len(t)))
 err=abs(a(v)-mat@v).max()
 print('explicit vs separated',err,flush=True)
 assert err<1e-9
 a,t,d=ladder(blocks(5),16)
 ids=np.flatnonzero(d>=2)
 r=1/np.sqrt(t[ids])
 def test(c,x0):
  def op(v):
   x=np.zeros(len(t))
   x[ids]=v*r
   return (a(x)[ids]+c*np.isin(d[ids],[7,8])*x[ids])*r
  val,z=eigsh(LinearOperator((len(ids),)*2,op),k=1,which='LA',v0=x0,tol=1e-6)
  print('78 coefficient, top relative form',c,val,flush=True)
  return z[:,0]
 w=np.sin(ids)
 for c in (0.,4.,10.,13.):w=test(c,w)
 # Restoring the two low rows with a finite penalty.
 r0=1/np.sqrt(t+1+100*(d<2))
 for c in (1.,4.):
  def goal(v):
   x=v*r0
   return r0*(a(x)+(c*np.isin(d,[7,8])-100*(d<2))*x)
  val=eigsh(LinearOperator((len(d),)*2,goal),k=1,which='LA',v0=np.cos(np.arange(len(d))),tol=1e-7,return_eigenvectors=False)
  print('low penalty 100, projected coefficient',c,'top relative form',val,flush=True)
if __name__=='__main__':run()
