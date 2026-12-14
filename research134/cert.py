from layout import *
from fractions import Fraction as F
from collections import defaultdict
data,dims=layout()
z=list(map(int,np.load(here/'candidate162.npz')['Z']))
assert sum(n*n for n in dims)==len(z)==len(data)
rows=[tuple(map(int,row)) for row in data]
target=Counter();got=Counter();free=Counter()
for (k,m,u,f,r,w),v in zip(rows,z):
 target[k]+=u*m*(9*r-2*f)*5000000
 got[k]+=u*m*v
 if v:free[k]+=u*m
res=Counter();idx=0;rank=0
for n in dims:
 A=[]
 for i in range(n):
  row=[]
  for j in range(n):
   k,m,u,f,r,w=rows[idx]
   v=z[idx];idx+=1
   a=(F(v)+F(target[k]-got[k],free[k])) if v else F(0)
   res[k]+=u*m*a
   row.append(m*a)
  A.append(row)
 assert A==list(map(list,zip(*A)))
 ind=[i for i in range(n) if A[i][i]]
 assert all(not any(A[i]) for i in range(n) if i not in ind)
 # scaled lower integer Schur bound on retained principal block
 M=[[(A[i][j]*2**24)//1-n*int(i==j) for j in ind] for i in ind]
 for k in range(len(M)):
  p=M[k][k];assert p>0
  for i in range(k+1,len(M)):
   for j in range(i,len(M)):M[i][j]-=M[k][i]*M[k][j]//p
   M[i][i]-=n
 rank+=len(ind)
assert res==target
print('classes',len(target),'blocks',len(dims),'rank',rank,'nullity',sum(dims)-rank)
print('sharp',81**2/(81/2))
