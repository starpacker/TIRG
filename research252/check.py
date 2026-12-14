from fractions import Fraction as Q
import numpy as np
# Wick: E[(f.Y) (sum Z'M Z) Z_j] for Gaussian coordinates,
# divergence-free tr M=0. Each j contributes (M+M.T) f.
M=np.array([[2,3,-1],[-4,-3,6],[1,1,1]])
f=np.array([2,-3,7])
I=np.eye(3,dtype=int)
v=np.einsum('i,jk,ij,kl->l',f,M,I,I)+np.einsum('i,jk,ik,jl->l',f,M,I,I)+np.einsum('i,jk,il,jk->l',f,M,I,I)
assert np.array_equal(v-M.T@f,M@f)
for r in range(48,65,4):
 w=r-56
 assert Q(2*w,2)*(112-1)==2*Q(7,8)*64*w-w
 print(r,112*w,-w)
