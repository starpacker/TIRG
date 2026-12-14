from mom import *
def solve(N):
 idx,A,B=matrix(N)
 qd=np.array([-sum(q[i] for i in p) for p in idx])
 L=sparse.diags(qd)
 Q=A[1:,1:]
 x,info=gmres(sparse.diags(1/Q.diagonal())@Q,-A[1:,0].toarray().ravel()/Q.diagonal(),rtol=1e-12)
 assert not info
 x=np.r_[1.,x]
 obs=[idx[orb((i,122-i))] for i in [H[1,j,0] for j in range(3)]]
 C=B.tocoo()
 mask=np.array([zero in p for p in idx])
 # derivative in x0 lowers zero multiplicity by one while gradient output F0 contains only nonzero inputs.
 nz=np.array([p.count(zero) for p in idx])
 D=sparse.csr_matrix((C.data*(nz[C.row]>nz[C.col]),(C.row,C.col)),shape=B.shape)
 def r(A,B,x):
  v=expm_multiply(sparse.bmat([[A,None],[B,A]],format='csr'),np.r_[B@x,x*0],start=0,stop=.064,num=65)[:,len(x):][:,obs]
  return v
 def delta(A,B,x):
  J=sparse.bmat([[A,None,None],[B,A,None],[None,B,A]],format='csr')
  y=expm_multiply(J,np.r_[x,x*0,x*0],start=0,stop=.064,num=5)[:,2*len(x):][:,obs]
  return y[-1]-y[-2]
 print('OU',delta(L,B,np.r_[1.,x[1:]*0]))
 v=r(A,B,x)
 print('peak grid',np.where(v[1:]*v[:-1]<0))
 for j in [1,4,8,16,24,32,48,64]: print(j,v[j])
 a,b,c=[delta(A,U,x) for U in (B,D,B-D)]
 print('total',a,'zero',b,'rest',c,'mixed',a-b-c)
if __name__=='__main__':solve(int(sys.argv[1]))
