from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research263'))
from mom import *
def load(N):
 file=Path(__file__).with_name('tmp%d.npz'%N)
 if file.exists():
  with np.load(file) as z:
   d=z['pts']
   return {tuple(i for i in p if i>=0):j for j,p in enumerate(d)},*[sparse.csr_matrix((z[k],z['indices'],z['indptr']),shape=(len(d),)*2) for k in 'AB']
 idx,A,B=matrix(N)
 assert np.array_equal(A.indices,B.indices) and np.array_equal(A.indptr,B.indptr)
 np.savez(file,pts=np.array([p+(-1,)*(N-len(p)) for p in idx]),A=A.data,B=B.data,indices=A.indices,indptr=A.indptr)
 return idx,A,B
def forces():
 c=np.zeros((2,123))
 for i in range(123):
  for n in (2,3):
   for p,r in tuples(n,P[i]):
    a=w(P[p[0]],P[p[1]])*.02 if n==2 else -1/6
    c[n-2,i]+=math.factorial(n)*r*a*a/math.prod(q[j] for j in p)
 return c
def weights(idx):
 out=[]
 c=forces()
 for p in idx:
  size=len(set(tuple(x) for x in np.sort(act[:,p],axis=1).tolist()))
  norm=math.prod(math.factorial(p.count(i)) for i in set(p))/math.prod(q[i] for i in p)/size
  out.append([len(p),norm]+[norm*math.comb(len(p)+n-1,n)*sum(q[i]*c[n-2,i] for i in p) for n in (2,3)])
 return np.array(out).T
def dual(N,M=16):
 idx,A,B=load(N)
 G=A+.02*B
 d,norm,b,a=weights(idx)
 e=np.zeros(len(idx));e[idx[orb((H[1,0,0],H[-1,0,0]))]]=1
 w=np.polynomial.legendre.leggauss(M)
 s=np.concatenate([.024*(w[0]+1),.008*(w[0]+1)+.048])
 h=np.concatenate([.024*w[1],.008*w[1]])
 # Gauss nodes, reuse uniform dense output Taylor interpolation on .004 cells
 V=expm_multiply(G.T,e,start=0,stop=.064,num=17)
 def ev(t):
  k=np.rint(t/.004).astype(int)
  dt=t-.004*k
  z=V[k].copy()
  for j in range(18,0,-1):z=V[k]+(dt[:,None]/j)*(G.T@z.T).T
  return z
 Y=ev(.064-s)
 Y[:M]-=ev(.048-s[:M])
 r=.02*B.T@(h@Y)
 T=A[1:,1:].T
 D=sparse.diags(1/T.diagonal())
 z,info=gmres(D@T,-D@r[1:],rtol=1e-12)
 assert not info
 z=np.r_[0.,z]
 print('reference',r[0]+(A.T@z)[0],np.max(abs((r+A.T@z)[1:])))
 C=np.exp(m*m)
 for i,u in [(N-1,a),(N,a),(N,b)]:
  j=i+1+int(u is a)
  v=u*(d==i)
  dyn=h@np.sqrt((Y*Y)@v)*math.sqrt(C)*(.471 if j%2==0 else .837)
  stat=math.sqrt((C-1)*((z if u is a else h@Y)**2@v)) if j%2==0 else 0
  print(i,j,dyn,stat)
 return idx,Y,h,z
if __name__=='__main__':dual(int(sys.argv[1]))
