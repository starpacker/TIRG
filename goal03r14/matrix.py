"""Second divergence comparison with a quadratic matrix correction."""
from screen import *
from math import comb,factorial
from projection import p3,p4,xyz,k as bare
q=bare+float(r)
ind=np.searchsorted(k,bare)
qmax=k+float(r)
def parts(w,l,d):
 C=1+k*(float(c)-float(h)/d)
 C[0]=1-float(h)*d
 M=C-w/l
 assert min(M)>0
 X=M[ind]
 w=w[ind]/l
 a=float(e1)+2*w
 const=(float(e0)+2*w[61]*float(b))**2/(4*X[61])
 N0=-a/(2*(X+q))
 poly=[np.c_[np.arange(123),122-np.arange(123)],p3,p4]
 norms=[const,((a+2*q*N0)**2/(4*X*q)).sum()]
 mat=[N0]
 for n,t in enumerate([p3,p4],2):
  K=bare[t];Y=q[t]
  R=.01*(K.sum(1)[:,None]-2*K)-float(b)/2 if n==2 else np.full_like(Y,-1/6)
  D=(Y*X[t]).sum(1)
  V=Y.sum(1)**2-(Y*Y).sum(1)
  F=(Y*R).sum(1)
  a=-n*F/(2*(D+V))
  mat.append(a)
  norms.append(factorial(n)/(4*(n+1))*(((F+2*V*a/n)**2)/(D*Y.prod(1))).sum())
 val=0.
 N=[]
 for u,t in enumerate(poly):
  amp=mat[u]**2/q[t[:,2:]].prod(1)
  val+=factorial(u)*amp.sum()
  for s in range(u+1):
   p=xyz[t[:,1:s+2]].sum(1)
   code=(p+9)@np.array([19**2,19,1])
   H=np.zeros((123,19**3))
   np.add.at(H,(t[:,0],code),amp)
   N.append((u,s,H))
 return M,X,val,norms,N
def estimate(w,l,d):
 M,X,val,norms,N=parts(w,l,d)
 tail=np.zeros((5,123,123))
 for u,b1,G in N:
  for v,b2,H in N:
   if b1!=b2:continue
   s=b1;m=u+v-2*s
   tail[m]+=comb(u,s)*comb(v,s)*factorial(s)*np.sqrt(factorial(m)*(G@H[:,::-1].copy().T))
 D=q*X
 err=[]
 for m,T in enumerate(tail):
  W=np.outer(q,q)/(D[:,None]+D[None,:]+m*D.min())
  err.append((m+1)*(m+2)/4*(W*T*T).sum())
 cost=np.sqrt(norms+[0.,0.])+np.sqrt([0.]+err)
 base=z@w+l*(float(E)+val+sum(norms))
 assert abs(base-cost14(w,l,d))<1.e-9
 y=z@w+l*(float(E)+val+sum(cost**2))
 print('l, d, M0',l,d,M[0],'base, upper',base,y,'noise',val)
 print('norms',np.round(np.sqrt(norms),6),'correction',np.round(np.sqrt(err),6),flush=True)
 return y
if __name__=='__main__':
 for w,l,d in [(np.eye(9)[2]/12,.082,3.7),(np.eye(9)[2]/12,.082,2.8),(np.eye(9)[2]/12,.09,2.45),(np.ones(9),7.6,1.2),(np.eye(9)[0],7.4,1.)]:
  estimate(w,l,d)
