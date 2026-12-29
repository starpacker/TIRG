import numpy as np
from scipy.sparse import csc_matrix,diags
from scipy.sparse.linalg import gmres
typ='u8,i4,i4,f8'
lo=np.fromfile('lo',typ);hi=None
wl=lo['f3']**.5
lam=lo['f2']/500
n=len(lo)
L=np.memmap('L',dtype='i4,i4,i8,i4,i4',mode='r')
def mat(A,N):
 return csc_matrix((A['f2'].astype(float),(A['f0'],(A['f1']%(n+5)))),shape=(N,n+5))
l=mat(L,n)/3e15
D=np.array([(int(z).bit_length()+6)//7 for z in lo['f0']])
eo=(-1.)**D
A=(l[:,:n]+diags(eo)@l[:,:n]@diags(eo))*.5;A.eliminate_zeros()
B=l[:,:n]-A;B.eliminate_zeros()
t=lam[1:]**-.5
R=diags(t*wl[1:]);E=diags(t/wl[1:]);M=-R@A[1:,1:]@E
def dual(p):
 u,info=gmres(M.T,E@p[1:],rtol=1e-13);assert not info
 return np.r_[0,R@u]
d0=np.eye(1,n)[0];d0+=dual(A.T@d0);d1=dual(B.T@d0);d2=dual(B.T@d1)
np.save("rows",np.asarray([d0,d1,d2]))
for i,d in enumerate([d0,d1,d2]):
 residual=A.T@d+(B.T@[d0,d1][i-1] if i else 0)
 print('stationary projection',i,'weighted residual %.3g'%np.linalg.norm(residual/wl))
 assert np.linalg.norm(residual/wl)<1e-6
