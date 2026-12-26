"""Independent high-precision Gaussian stationary endpoint audit of finite preparation theorem."""
import mpmath as M,json
from pathlib import Path
M.mp.dps=70
I=M.eye(2)
A=M.matrix([[-1,M.mpf('.7')],[-M.mpf('.7'),-3]])
def cov(B):
 mat=M.matrix(4);rhs=M.matrix(4,1)
 for i in range(2):
  for j in range(2):
   p=2*i+j;rhs[p]=-2*I[i,j]
   for k in range(2):
    mat[p,2*k+j]+=B[i,k];mat[p,2*i+k]+=B[j,k]
 z=M.lu_solve(mat,rhs);return M.matrix([[z[2*i+j] for j in range(2)]for i in range(2)])
C=cov(A);F=A*C+I
assert M.norm(F+F.T)<M.mpf('1e-60')
def trace(A):return sum(A[i,i]for i in range(A.rows))
T=M.mpf('.016');rows=[]
for delta in map(M.mpf,['.001','.01','.05','.1','.5']):
 B=A-delta*I;Cd=cov(B);V=(C**-1+delta*I)**-1
 R=(-I+F)*(C**-1+delta*I)
 assert M.norm(R*V+V*R.T+2*I)<M.mpf('1e-60')
 res=R-B;fee=trace(res*V*res.T)
 # exact forward/reverse drift residual equality under stationary reference
 revref=-2*V**-1-R;revtrue=-2*Cd**-1-B
 reverse_fee=trace((revref-revtrue)*V*(revref-revtrue).T)
 assert abs(fee-reverse_fee)<M.mpf('1e-60')
 Cx=Cd*M.expm(B.T*T);L=M.matrix(4)
 for i in range(2):
  for j in range(2):
   L[i,j]=L[i+2,j+2]=Cd[i,j];L[i,j+2]=Cx[i,j];L[i+2,j]=Cx[j,i]
 D=V**-1-Cd**-1;DD=M.matrix(4)
 for i in range(2):
  for j in range(2):DD[i,j]=DD[i+2,j+2]=D[i,j]/2
 aff=M.sqrt(M.det(Cd)/M.det(V))/M.sqrt(M.det(M.eye(4)+L*DD))
 sqend=2-2*aff
 assert 0<=sqend<=T*fee
 H2=2-2*(M.det(Cd)*M.det(V))**M.mpf('.25')/M.sqrt(M.det((Cd+V)/2))
 alpha=1+delta
 coeff=M.mpf('.7703784409657117')/M.sqrt(alpha)
 assert M.sqrt(H2)<=coeff*M.sqrt(fee)
 rows.append(dict(delta=str(delta),actual_endpoint_sq=float(sqend),cert_endpoint_sq=float(T*fee),actual_stationary_H=float(M.sqrt(H2)),cert_stationary_H=float(coeff*M.sqrt(fee)),forward_reverse_fee_residual=float(abs(fee-reverse_fee))))
out=dict(scope='two-dimensional interacting linear OU independent mathematical calibration, not TIRG physical result',rows=rows)
print(json.dumps(out,indent=2));Path('linear_audit.json').write_text(json.dumps(out,indent=2)+'\n')
