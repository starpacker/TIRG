from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research152'))
from check import weights,d,k,np,softmax,permutations
here=Path(__file__).resolve().parent
def bernoulli(p,y,x,loss):
 v=np.zeros((4,len(p)+1,len(x)))
 E,F,G,H=v
 E[0]=1
 for i,(t,z) in enumerate(zip(p,y)):
  src=v[:,:i+1]*t
  v[:,:i+1]*=1-t
  a,b,c,h=src
  c+=2*b*z
  b+=a*z
  h+=a*(x-z)**2
  v[:,1:i+2]+=src
 assert np.max(abs(E.sum(0)-1))<1e-12
 j=np.arange(len(E))[:,None]
 F/=np.maximum(j,1)
 G/=np.maximum(j*(j-1),1)
 H/=np.maximum(j,1)
 lo=(2*x*F[2:]-G[2:]).sum(0)
 gap0=E[0]*x*x
 # one success: choose lower zero, upper X^2 minus accepted variance
 one=loss*E[1]*x*x+(1-loss)*(x*F[1]+H[1]/4)
 gap2=loss*((H[2:]/j[2:])+(1-1/j[2:])*(E[2:]*x*x-2*x*F[2:]+G[2:])).sum(0)
 return np.array([E[0],E[1],lo,gap0,one,gap2])
def run(both,cap):
 L,U=weights(both)
 X=np.loadtxt(d/f'scores{both}.txt')
 out=[]
 for s in k:
  rows=k[k!=s]
  A=np.array(list(permutations(rows))).T
  w=softmax(L[rows[:,None],A].sum(0))
  for t,i in enumerate(rows):
   J=A[t]
   x=X[i,J]
   loss=-np.expm1(np.minimum(0,np.log(cap)+U[s,J]-L[i,J]))
   sel=rows!=i
   B=A[sel]
   p=np.exp(np.minimum(0,L[i,B]-L[rows[sel,None],B]-np.log(cap)))
   v=bernoulli(p,X[i,B],x,loss)@w
   out.append([s,i,*v,2*v[2],2*v[2:].sum()+46*w@x**4])
 np.savetxt(here/f'hits{both}_{cap}.txt',out)
 print(both,cap,np.mean(out,0)[2:])
if __name__=='__main__':
 for b in (0,1):
  for c in (.5,1,2,4):run(b,c)
