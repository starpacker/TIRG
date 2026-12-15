"""Rational uniform constants for the 03R.16 Gaussian shifts."""
from coarse import F, q, shell, r, up, kernel, data, p3, p4, xyz, ceil, np
from collections import Counter
from math import prod

O=(9,18,45)
lam=F('.00165')
rho=sum(O)+3*r
Q=[k+r for k in O]

def triple():
 # Every allowed zero-sum momentum triple contains one entry per shell.
 # The adjacency of two fixed shells is biregular.
 t=p3
 K=9*(xyz**2).sum(1)
 rows=t[(K[t]==np.array(O)).all(1)]
 assert len(rows)==24
 m=[int((K==k).sum()) for k in O]
 assert m==[6,12,24]
 for col,M in zip(rows.T,m):
  hist=Counter(col)
  assert len(hist)==M and set(hist.values())=={24//M}
 # Distinct 45-shell legs determine the entire triple. A low leg pair
 # has positive inner product so at most half of its squared norm enters.
 assert ((xyz[rows[:,0]]*xyz[rows[:,1]]).sum(1)>0).all()
 h2=1/(3*2*(24*lam)**2*prod(Q))
 v2=h2*max(Q)/rho**2
 print('H, v2',float(up(h2)),float(up(v2)))
 assert h2<F('.094')**2 and v2<F('.0081')**2
 # Matrix for the v infinity norm has off-diagonals
 # a_ij=1/(2*rho*lam*sqrt(m_i*m_j*q_i*q_j)).
 # Use the determinant and the 2x2 principal minors.
 A=[M*q0 for M,q0 in zip(m,Q)]
 c=1/(2*rho*lam)
 aij2=[c*c/(x*y) for x,y in zip(A,A[1:]+A[:1])]
 b=F('.034')
 det=b**3-b*sum(aij2)-2*c**3/prod(A)
 assert b*b>max(aij2) and det>0
 print('v inf test, determinant',float(b),float(det))

def matrix():
 scale=2**53
 def units(u,fn):
  terms,ix,_=data[u]
  vals=[ceil(scale*fn(seq)*kernel(t)**2) for seq,t,_,_ in terms]
  assert min(vals)>=0 and sum(x*t[2] for x,t in zip(vals,terms))<2**63
  return np.array(vals,np.int64)[ix]
 L=np.zeros(123,np.int64)
 np.add.at(L,p3[:,2],units(1,lambda t:1/q[t[2]]))
 P=xyz[p4[:,2]]+xyz[p4[:,3]]
 assert abs(P).max()<=6
 B=np.zeros(13**3,np.int64)
 np.add.at(B,(P+6)@np.array([169,13,1]),units(2,lambda t:1/(q[t[2]]*q[t[3]])))
 l=up(F(int(L.max()),scale))
 h=up(F(int(B.max()),scale))
 print('N1,N2',float(l),float(h))
 assert l<F('.058') and h<F('.0201')
 dn=np.zeros(123,np.int64)
 np.add.at(dn,p4[:,3],units(2,lambda t:4/q[t[2]]))
 return dn, B, scale

if __name__=='__main__':
 triple()
 dn,B,scale=matrix()
 print('dn max',float(F(int(dn.max()),scale)))
