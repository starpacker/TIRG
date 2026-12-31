"""Arithmetic only: exact shell multiplicities for the already frozen R72 Hartree rule.
No simulation, no new acquisitions or confirmation. Positive Yukawa sum has analytic tail bound."""
import math,json,numpy as np
beta_r=.0603496142759483;beta_H=.007938130607005583
b=1/(2*math.pi*.28);m=9*b*b;c=2*math.pi*b;v=math.exp(-c)
tau_inf=-2*math.pi/27+beta_r/9
F_inf=-.02*math.sqrt(3)*4*math.pi/3+beta_H/3**2.5
# Sum over full cube [-J,J]^3. Remainder bounded by cube surface shells
# 24 j²+2 points, Euclidean norm >= j.
J=12
S=math.fsum(math.exp(-c*math.sqrt(i*i+j*j+k*k))/math.sqrt(i*i+j*j+k*k)
  for i in range(-J,J+1) for j in range(-J,J+1) for k in range(-J,J+1) if i or j or k)
# sum_{j>J} j v^j = v^(J+1) ((J+1)-Jv)/(1-v)^2;
# sum_{j>J} v^j/j <= v^(J+1)/((J+1)(1-v)).
tail=v**(J+1)*(24*((J+1)-J*v)/(1-v)**2+2/((J+1)*(1-v)))
C_lo=-2*math.pi**2*b/9+math.pi*S/9
C_hi=C_lo+math.pi*tail/9
coef=(-C_hi/6,-C_lo/6)
# floating arithmetic is independently checkable; all sums positive with analytic tail,
# broad rigorous sign bound uses e^-c < .029 and pi,b simple inequalities in report.
def count(R):
    q=np.arange(-R,R+1,dtype=np.int64)**2
    a=np.bincount((q[:,None]+q[None,:]).ravel(),minlength=2*R*R+1)[:R*R+1]
    counts=a.copy()
    for j in range(1,R+1): counts[j*j:]+=2*a[:R*R-j*j+1]
    return counts
rows=[]
for R in (3,4,5,6,8,12,16,24,32,64,128,256,512):
    q=count(R); n=np.arange(len(q));N=int(q.sum())
    shell_sum=float(np.dot(q,1/(9*n+m)))
    tau=m/R**2-shell_sum/(6*R)+beta_r/9
    F=-.02*math.sqrt(3)*(N-m*shell_sum)/R**3+beta_H/3**2.5
    rows.append(dict(R=R,N=N,S_R=shell_sum,S_minus_volume= shell_sum-4*math.pi*R/9,tau=tau,F=F,R_mass_shift=R*(tau-tau_inf),R_field_shift=R*(F-F_inf),R_shift_minus_m_over_R=R*(tau-tau_inf)-m/R))
print(json.dumps(dict(scope='exact shell-count arithmetic frozen predictor only; no physical model solve',b=b,m=m,tau_limit=tau_inf,F_limit=F_inf,yukawa_cube_J=J,yukawa_sum=S,yukawa_tail_upper=tail,C_approx=C_lo,tau_shift_coefficient_approx=coef[0],analytic_broad_coefficient_bounds=[.161,.208],rows=rows),indent=2))
