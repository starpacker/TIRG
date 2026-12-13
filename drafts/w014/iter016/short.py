from algebra import *
import sympy as sp
pairs=[(u,n(u),v,n(v)) for u,v in __import__('itertools').combinations_with_replacement((p,q,r),2)]+[(p,r,n(q),n(q))]
U=sorted(K-set([p,q,r,n(p),n(q),n(r)]))
A={k:tuple(Hess(L,k,n(k)) for L in pairs) for k in U}
Z=A[o];B=tuple(drift(L,o) for L in pairs)
print(Z,B)
print('types',len(set(A.values())))
V=sorted(set(A.values()))
m=len(pairs)
for d in [1,2]:
 polys=list(__import__('itertools').combinations_with_replacement(range(m),2)) if d==2 else []
 H=sp.Matrix([list(x)+[x[i]*x[j] for i,j in polys] for x in V])
 g=sp.Matrix([list(B)+[(Z[i]*B[j]+Z[j]*B[i])/2 for i,j in polys]])
 print('order',d,'shape',H.shape,'rank',H.rank(),'rank added',H.col_join(g).rank())
 for u in H.nullspace():
  if (g*u)[0]!=0:
   print('coeffs',list(u),'injection',g*u);break
