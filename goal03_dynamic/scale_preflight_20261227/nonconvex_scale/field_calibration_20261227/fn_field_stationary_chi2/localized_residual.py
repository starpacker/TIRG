"""Full finite-center / outer residual localization with actual stationary tail.
Coarse S=30000 is rigorous but NOT an entropy-mgf optimum."""
from chi2_sharper import *
r=F(float(-1.9815948315247183));Hact=F(float(-7.704731877169397));S=I(30000)
cenergy=iv.sqrt(I(22*g*g*max(Ks)/u))/2
A3=2*cenergy*iv.sqrt(I(F(max(Ks),2))*b4)
# χ2 exact transport derivative constants from prior conservative bounds.
# full-tail Ustar=U−χ3−χ2. Radial Euler protects denominator.
Gmin=I('.17')
Gmin_actual=(4-3*cenergy-I('.2'))*I(u/24)-I(abs(r))/S**2
assert Gmin_actual.a>=Gmin.b and I(A2new).b/S.a**2 < I(u/240).a if False else True
assert (A2new/S**2).b <= I(u/240).a
assert Gmin_actual.a>=Gmin.b
C1g=C1new;C2g=C2;C1_2=G2;C2_2=H2
Gmax=I(227)/S**2+C+C1g/S+C1_2/S**2
HGmax=I(227)/S**2+3*C+C2g/S+C2_2/S**2
Vmax=B+C1g+C1_2/S+I(abs(Hact))/S**2
DVmax=2*B+C2g+C2_2/S
Bt=2*Vmax/Gmin
DBt=6*HGmax*Vmax/Gmin**2+2*DVmax/Gmin
# Exact cancellation degrees5/4 leaves radial defect degree3/2/1.
R3=(B+C1g)*(I(227)+C1_2)+C1_2*C1g+I(abs(Hact))*C
R2=C1_2*(I(227)+C1_2)+I(abs(Hact))*C1g
R1=I(abs(Hact))*(I(227)+C1_2)
Ftail=(R3+R2/S+R1/S**2)/Gmin+N*DBt/S**2
# Transition ζ=10t³−15t⁴+6t⁵, t∈[0,1]; |∇ζ|≤2/S≤4/R.
# sin anchor grad ≤|Heff|+g Kmax N² R²; Heff small known, use H+g ΣKs ≤ absolute.
svals=[1/(m+k)for k in Ks];Sg=sum(svals)
Heff_bound=abs(Hact)+g*sum(F(k)/(m+k)for k in Ks)
Gsin=I(Heff_bound)/S**2+I(g*max(Ks)*N*N)
Gstar=Gsin+C1g+C1_2/S+4*(A3+A2new/S+I(5)/S**3)
Blin=I(2*g*N)
Bstar=Blin+Bt/S**2
DBstar=Blin+DBt/S**2+4*(Blin+Bt/S**2)
Ustar=C+I(227)/S**2+Gstar/S
Vstar=B+I(abs(Hact))/S**2+Gstar
Ftrans=Bstar*Ustar+Vstar/S**2+N*DBstar/S**4
Couter=max(Ftrans.b,(Ftail/S**4).b)
# Actual stationary Lyapunov V=e^{R²}; valid |eps|<=1.
c4=I(u/3-g*g*max(Ks)/4)
assert (c4-I(F(2*N,10000))-I(2*abs(r)+4)/100-I(2*abs(Hact))/1000).a>0
log_M=I(100)+iv.ln(I(1+2*N+100*(2*abs(r)+4)+20*abs(Hact)))
log_actual_tail=2*iv.ln(Couter)+log_M+4*iv.ln(I(8)/iv.exp(1))-S**2/2
# Reference anchor normalization lower: central matching sin χ_M and tail e^5
# removed at most e^5 * true passive tail. μ mgf E exp(R²/2) via D2 and Gaussian.
D2=I('1.205727436382')
log_mu_mgf=iv.ln(D2)-sum(iv.ln(1-2*I(s))for s in svals)/4
mu_tail=iv.exp(log_mu_mgf-S**2/2)
lost=iv.exp(5)*mu_tail
# Z_U≥Z_G exp(−E_G[U−U_G]); Zstar≥1−lost.
log_ZG=I(F(N,2))*iv.ln(2*iv.pi)-sum(iv.ln(I(m+k))for k in Ks)/2
mean_diff=I((r-m)*Sg/2+u*Sg*Sg/8)
log_ZU=log_ZG-mean_diff
a4=I('.033')
# Ustar≥(1−c)Q2+(1−c−.1)Q−|r|R²/2−5≥a4 R⁴−5
assert ((1-cenergy-I('.1'))*I(u/24)-I(abs(r))/2/S**2).a>=a4.b
log_area=iv.ln(2)+I(F(N,2))*iv.ln(iv.pi)-iv.ln(iv.gamma(I(F(N,2))))
n=I(F(N+8,4))
log_radial=-a4*S**4/2-iv.ln(4)+n*iv.ln(2/a4)+iv.ln(iv.gamma(n))
log_ref_tail=2*iv.ln(Couter)+5+log_area+log_radial-log_ZU-iv.ln(1-lost)
# Output strictly safe finite decimal upper for total L2, since tail log enormous negative.
# use exp(log_ref_tail) and outward interval; lost similarly.
ref_total=iv.sqrt(I('.395853667')**2/(1-lost)+iv.exp(log_ref_tail))
out=dict(scope='finite exact S=30000 splice, rigorous full reference L2 and ACTUAL outer stationary E F² localization; actual central E F² and entropy closure unproved',splice_radius_inner=30000,splice_radius_outer=60000,chi2_fraction_Q_upper=U(A2new/S**2/I(u/24)),tail_gradU_lower_R3=.17,tail_F_uniform_upper=U(Ftail),outer_F_R4_coefficient_upper=U(Couter),actual_stationary_log_E_exp_R2_upper=U(log_M),actual_outer_log_E_F2_upper=U(log_actual_tail),reference_outer_log_E_F2_upper=U(log_ref_tail),reference_normalization_loss_log_upper=U(iv.ln(lost)),reference_full_F_L2_upper=U(ref_total))
(P/'LOCALIZED_RESIDUAL.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
