"""Gaussian-dominated original passive MH residual edge energy.
Only deterministic moment algebra; no physical acquisitions or gate bound."""
from mh_preparation_edge_hodge import *
from collections import defaultdict
a=F(7,10);v=[1/(F(int(q))+a)for q in Q];M2=sum(v);cc,rr,m,mf,var,res,grad=make(a)
# Coefficients below are exact rational. Gaussian Hermite contractions.
rc={(i,j):r for (i,j,k),r in zip(pairs,rr)}
A=defaultdict(F);B0=F(0);rx3=F(0);rx1=F(0);C3=F(0);ctr=F(0);ct2=defaultdict(F)
for (i,j,k),c,r in zip(pairs,cc,rr):
    l=len(W)-1-k
    A[k]+=r*v[i]*v[j]/M2
    B0+=4*r*r*v[i]*v[i]*v[j]/M2
    s=(r+rc[j,l]+rc[l,i])/3
    rx3+=6*s*s*v[i]*v[j]*v[l]
    if k==61:rx1+=3*s*v[i]
    c/=3
    C3+=c*c;ct2[k]+=c*c
    if k==61:ctr+=c
A2=sum(q*q for q in A.values());B2=B0-4*A2
assert B2>=0 and res-2*A2-B2>=0
rx2=rx3+v[61]*(rx1-m)**2
# Gaussian quadratic residual conditioned on the real field at any grid site.
rphi6=M2**3*(15*res+720*A2+90*B2)
# Weighted Gaussian divergence-free residual implies r.(Q+a)x = -m*(Q0+a)*x0.
# The true quartic drift is G=Qx+proj(phi^3)/6.
rG2sqrt=abs(float(m))*math.sqrt(float(F(int(Q[61]))+a))+float(a)*math.sqrt(float(rx2))+math.sqrt(float(rphi6))/6
# Actual Gibbs domination over shifted full Gaussian.
logcap=F(3,2)*a*a-a*M2/2+M2*M2/8
cap=math.exp(float(logcap))
R0=2*h*float(res)+h*h*rG2sqrt**2
# For 1/2[ r(x)+r(y) ].Delta on actual stationary accepted edges,
# detailed balance and Jensen give square <= E_mu,q0[(r(x).Delta)^2].
# Cubic trapezoidal defect T(Delta,Delta,Delta)/2.
# T symmetric Fourier coefficients c. Exact Wick norm for T(Z,Z,Z).
Tzzz=math.sqrt(float(6*C3+9*ctr*ctr))
# G=(Q+M2/2)x + (1/6) Wick projected phi^3.
nGlinear=math.sqrt(float(sum((int(q)+M2/2)**2*z for q,z in zip(Q,v))))
nGcube=math.sqrt(float(M2**3/6)) # projecting reduces full Wick field norm
nG2=nGlinear+nGcube
# stronger linear Gaussian Lp triangle bound
nG4=3**.25*nGlinear+3**1.5*nGcube
nG6=15**(1/6)*nGlinear+5**1.5*nGcube
smax=math.sqrt(float(max(ct2.values())))
# T(Z,Z,G) conditional Gaussian quadratic; trace only zero mode.
G02=math.sqrt(float((1+M2/2)**2*v[61]))+nGcube
TzzG=math.sqrt(2*smax*smax*nG2*nG2+float(ctr*ctr)*G02*G02)
TzGG=smax*nG4*nG4
TGGG=smax*nG6**3
s=math.sqrt(2*h)
tbound=.5*(s**3*Tzzz +3*h*s*s*TzzG+3*h*h*s*TzGG+h**3*TGGG)
rmid=math.sqrt(cap*R0);rtrap=math.sqrt(cap)*tbound
bound=(rmid+rtrap)**2
# passive Dirichlet budget = E_mu q0 alpha r_edge^2; no factor 'one half' until Dirichlet form.
nprep=48;D=4096
spec=max(F(1),F(nprep*nprep,D),max((1-F(i,D)**nprep)**2/(1-F(i+1,D)) for i in range(D-1)))
# Exact rational interval envelope of the finite 48-term spectral propagator.
prep_l2=math.sqrt(float(spec)*bound/2)
data=dict(prep_spectral_envelope_upper=float(spec),prep_linear_gauge_remainder_l2_upper=prep_l2,scope='original MH exact rational Gaussian contractions, conservative analytic numeric displays; not observation-conditioned and not Gate D',
a=float(a),gauss_cap=cap,gauss_r2=float(res),gauss_r_dot_x2=float(rx2),gauss_r_phi6=float(rphi6),gauss_A2=float(A2),gauss_B2=float(B2),
gauss_r_dot_G_l2_upper=rG2sqrt,midpoint_l2_upper=rmid,trapezoid_l2_upper=rtrap,edge_energy_upper=bound,raw_force_gauss2=float(mf*mf+var),
Tzzz=Tzzz,TzzG_upper=TzzG,TzGG_upper=TzGG,TGGG_upper=TGGG)
(HERE/'MH_PREPARATION_EDGE_BUDGET.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
