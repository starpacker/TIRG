import numpy as np
from itertools import product
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,eye,hstack,vstack
n=6
cam=np.array([[.78,.14,.08],[.14,.63,.23],[.08,.23,.69]]*2)
m=3
def run(bias):
 K=np.zeros((n,n))
 for i in range(n):
  for j in range(n):
   a=1-2*(i//3)
   K[i,j]=.1/6+.9*(i//3==j//3)*[.2,.4+.3*a+bias,.4-.3*a-bias][(j-i)%3]
 assert min(K.ravel())>=0 and np.allclose(K.sum(0),1)
 # H_i(a,y,b) at five frame cuts
 D=5*n*m*n
 def index(i,a,y,b):return ((i*n+a)*m+y)*n+b
 A=[];B=[]
 for j in range(n):
  for y in range(m):
   for i in (0,4):
    q=np.zeros(D)
    for k in range(n):
     q[index(i,k,y,j) if i==0 else index(i,j,y,k)]=1
    B.append(cam[j,y]/n);A.append(q)
 for i in [1,2,3]:
  q=np.zeros(D);q[i*n*m*n:(i+1)*n*m*n]=1
  A.append(q);B.append(1)
 A=csr_matrix(A)
 M=[];N=[];V=[]
 for i,x,y,z,w in product(range(4),range(n),range(m),range(m),range(n)):
  p=((i*n+x)*m+y)*m*n+z*n+w
  for j in range(n):
   M.extend([p,p])
   N.extend([index(i,x,y,j),index(i+1,j,z,w)])
   V.extend([K[j,w]*cam[w,z],-K[j,x]*cam[x,y]])
 C=csr_matrix((V,(M,N)),shape=(4*n*n*m*m,D))
 e=eye(C.shape[0])
 out=linprog(np.r_[np.zeros(D),np.ones(C.shape[0])/2],A_ub=vstack([hstack([C,-e]),hstack([-C,-e])]),b_ub=np.zeros(2*C.shape[0]),A_eq=hstack([A,csr_matrix((len(B),C.shape[0]))]),b_eq=B,options={'primal_feasibility_tolerance':1e-10})
 assert out.success
 base=np.zeros(D);flip=base.copy()
 for i,x,y in product(range(5),range(n),range(m)):
  base[index(i,x,y,x)]=cam[x,y]/n
  flip[index(i,x,y,(x+3)%6)]=cam[x,y]/n
 def pdf(word):
  p=np.ones(n)/n
  for y in word:p=(p*cam[:,y])@K
  return p.sum()
 tv=sum(abs(pdf(t)-pdf(t[::-1])) for t in product(range(m),repeat=5))/2
 print(bias,tv,*[abs(C@q).sum()/2 for q in [base,flip,out.x[:D]]],abs(A@out.x[:D]-B).max(),flush=True)
 assert tv<=out.fun+1e-7
 np.savez(__file__.replace('cut.py','control'+str(bias)+'.npz'),K=K,H=out.x[:D].reshape(5,n,m,n),cam=cam)
for b in [0,.001,.02]:run(b)
