from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research267'))
from run import *
out=Path(__file__).parent
def calc(j):
 f,ad,solve,obs,r=model()
 e=np.zeros(len(r));e[obs[j]]=1
 v=e
 nodes,wt=np.polynomial.legendre.leggauss(4)
 t=(1+nodes)*.002
 U=[]
 for i in range(16):
  z=v
  y=np.tile(v,(len(t),1))
  for k in range(1,16):
   z=ad(z)*(.004/k)
   y=y+((t/.004)**k)[:,None]*z
   v=v+z
  U.append(y)
 Y=np.vstack(U)
 Y[16:]-=Y[:-16].copy()
 h=np.tile(wt*.002,16)
 b=h@Y
 idx,A,B=load(5)
 x,n,rate,T=edge(idx)
 p=np.r_[list(map(len,idx)),np.full(len(x),6)]
 even=(p%2==0)
 a=b.copy();a[even]=0
 rhs=ad(a)*even
 sel=even.copy();sel[0]=False
 def op(y):
  u=np.zeros_like(e);u[sel]=y
  return -ad(u)[sel]/r[sel]
 w,info=gmres(sparse.linalg.LinearOperator((sum(sel),)*2,op),rhs[sel]/r[sel],rtol=2e-11,maxiter=30)
 assert not info
 z=np.zeros_like(e);z[sel]=w
 d=(ad(z)+rhs)*even
 print('static',d[0],max(abs(d[1:])),flush=True)
 np.savez(out/('tmp%d.npz'%j),Y=Y,h=h,z=z)
 c=forces()
 deg=decode(x)
 m5=weights(idx)
 for k,i in [(5,3),(6,2),(6,3)]:
  v=np.zeros_like(e)
  if k==5:v[:len(idx)]=m5[3]*(p[:len(idx)]==5)
  else:v[len(idx):]=n*math.comb(k+i-1,i)*(q[deg]*c[i-2,deg]).sum(1)
  C=np.exp(m*m)
  dyn=np.sqrt(C)*(.471 if i+k==9 else .837)*h@np.sqrt(Y**2@v)
  stat=np.sqrt((C-1)*(z**2@v)) if i+k==9 else 0
  print(k,i,dyn,stat,(dyn+stat)/abs(d[0]),flush=True)
if __name__=='__main__':calc(int(sys.argv[1]))
