from algebra import *
from math import comb
import sympy as sp
# v=e_q+e_-q, restrict to m + a(e_2q+e_-2q)
u=s(q,q)
modes=[[o],[u,n(u)]]
D=[(q,)*i+(n(q),)*(4-i) for i in range(5)]
def coeff(f):return sum(F(comb(4,i),24)*f(L) for i,L in enumerate(D))
def matrix(u,v):return coeff(lambda L:sum(Hess(L,i,j) for i in u for j in v))
P=sp.Matrix([[-matrix(i,j) for j in modes] for i in modes])
d=sp.Matrix([coeff(lambda L:sum(drift(L,i) for i in v)) for v in modes])
print(P,d,P.inv()*d)
