from pathlib import Path
exec((Path(__file__).resolve().parents[1]/'research124/check.py').read_text())
def plus(*args):
 return {k:sum(u.get(k,0) for u in args) for k in set().union(*args)}
P=scale(18,c)
z=plus(scale(-36,one),scale(72,c))
def J(x,y):return scale(2,pr(mul(x,y,True)))
def T(x,y):return pr(mul(mul(e,x),y))
I=[i,j]
U=[scale(s.sqrt(2),cos(*v)) for v in [(0,1),(2,1)]]
# include (2,3)? radius sqrt13 excluded, (0,3) from T(z,x) via 3e-i=(2,3), 3e-j=(2,1)
def mat(X,Y,f):return s.Matrix([[f(x,y) for y in Y] for x in X])
def rhs(x,y):
 return pair(T(x,y),plus(F,scale(-1,P)))+pair(H(x),J(e,y))+pair(H(y),J(e,x))+pair(scale(s.Rational(1,4),e),J(x,y))
L=mat(I,I,lambda x,y:pair(x,H(y)))
M=mat(U,U,lambda x,y:pair(x,H(y)))
B=s.Matrix(2,2,s.symbols('a:4'))
B=B.subs(s.solve(list(M*B+B*L+B/4-mat(U,I,rhs)),list(B)))
R=mat(I,U,lambda x,y:pair(x,plus(J(e,y),scale(-1,T(z,y)))))
S=B-mat(U,I,lambda x,y:pair(x,T(z,y)))
D=mat(I,I,lambda x,y:pair(x,J(z,y)))+R*M.inv()*S
print(L,M,B,R,S,D,s.simplify(D[1,0]-D[0,1]))
for x in I+U:
 def checkspan(w,b):
  assert not pr(plus(w,*[scale(-pair(w,v),v) for v in b]))
 checkspan(H(x),I if x in I else U)
for x in I:
 checkspan(T(z,x),U)
 checkspan(J(e,x),U)
 # adjoint J(e,.)^T x = 2 projection(18 ex - grad e * grad x)
 checkspan(plus(scale(36,pr(mul(e,x))),scale(-1,J(e,x))),U)
 checkspan(T(plus(F,scale(-1,P)),x),U)
 # adjoint J(x,.)^T e for rhs
 checkspan(plus(scale(2*(9 if x==i else 45),pr(mul(e,x))),scale(-1,J(e,x))),U)
assert D[1,0]-D[0,1]==-864
assert (R*M.inv()*S)[1,0]-(R*M.inv()*S)[0,1]==1728
