# Pure finite-dimensional algebra audit, not physical model approximation.
import sympy as S
W=S.diag(2,3,5); B=S.Matrix([[1,2,0],[-1,0,3],[2,-3,1]])
M=[S.eye(3),S.Matrix([[2,1,0],[1,-1,3],[0,3,0]]),S.Matrix([[0,1,2],[1,2,-1],[2,-1,1]])]
def syl(X):return S.Matrix(3,3,lambda i,j:X[i,j]/(W[i,i]+W[j,j]))
Q=[]
for j in range(3):Q.append(syl(M[j]+(B.T*Q[j-1]+Q[j-1]*B if j else S.zeros(3))))
K=[Q[j]*W-W*Q[j]+(B.T*Q[j-1]-Q[j-1]*B if j else S.zeros(3))for j in range(3)]
src=[M[j]*W-W*M[j]+(B.T*M[j-1]-M[j-1]*B if j else S.zeros(3))for j in range(3)]
for j in range(3):
 assert Q[j].T==Q[j]
 assert K[j].T==-K[j]
 assert W*K[j]+K[j]*W==src[j]+(B.T*K[j-1]+K[j-1]*B if j else S.zeros(3))
# Polynomial coefficient of W_g^2: exact cancellation.
W2=[W*W,-W*B-B*W,B*B]
for j in range(3):
 assert sum((Q[i]*W2[j-i]-W2[j-i].T*Q[i]for i in range(j+1)),S.zeros(3))==src[j]
# finite series check of exponential divided difference formula:
# Q L^m-(L^*)^m Q = sum_i (L^*)^i K L^(m-1-i).
g=S.symbols('g');L=W-g*B;q=sum((Q[i]*g**i for i in range(3)),S.zeros(3));k=sum((K[i]*g**i for i in range(3)),S.zeros(3))
def trunc2(mat):return mat.applyfunc(lambda x:S.Poly(S.expand(x),g).nth(0)+S.Poly(S.expand(x),g).nth(1)*g+S.Poly(S.expand(x),g).nth(2)*g*g)
for m in range(1,7):
 assert trunc2(q*L**m-(L.T)**m*q-sum((L.T**i*k*L**(m-1-i) for i in range(m)),S.zeros(3)))==S.zeros(3)
print("PASS exact algebra: Sylvester K0,K1,K2, square term, exponential power coefficients m=1..6; NOT physical evaluation.")
