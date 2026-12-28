# 真实 physical mass/field calibration 的独立可辨识归一、Ward/charge 障碍与 actual mixed-current resolvent

原 actual fixed physical drive, R3–5 既定 binary calibrated 参数，R6 只冻结相机几何/有界物理参数包，无 R6 实际标定数值或留出数据。无新物理采样、不改 camera/time/noise/确认集。**严格 finite-R actual response domain/Dirichlet normalization, exact physical operator geometry and signed transfer formula；未证明实际 static Schur sign、weighted observer signed lower、Wilson p scaling 或 Gate D。**

## 1. Actual independent mass/field score and neutralization, not p by A/B ratio

For actual stationary partner ρ_±, L_±=−A_±+T_±, true physical mass modulation M_f=½∫ fφ², field X_f=∫ fφ. Perturb F_±=−∇M_f±H_c′∇X_f (partner-consistent field compensation; H_c′ chosen by uniform zero-mean calibration continuation, not selected by sign). Exact finite-R score
 s_±=(A_±+T_±)^−1 δ^-_{ρ_±}F_±.
Root ACTUAL_FINITE_R_PHYSICAL_RESPONSE_DOMAIN_ZH.md proves H¹ stationary tangent at fixed finite R, no Gaussian replacement. Set s=∂ logρ_s=[(1+d)s_++(1−d)s_-]/2, d′=(1−d²)(s_+−s_-)/2.
For spatial Fourier charge k≠0, nonzero-k score has charge k; the uniform mean constraint is automatically first-order zero by translation, so a uniform field shift cannot cancel nonzero-k response. Compensation means **same spatial f_k field profile with coefficient from homogeneous H_c′(r)**, not an arbitrary rootwise chosen scalar or magically inferred nonzero-k mean constraint.

The physical neutral odd composite P_k=Re[X_-k s_s^{cal,r,k}] (even-reference score s_s) is a natural independent direction. Exact calibrated mass→spin derivative is
 ∂〈d X_-k〉_{ρ_s} = 〈d′ X_-k〉+〈d X_-k s〉
 =½(〈X_-k s_+〉_{ρ+}−〈X_-k s_-〉_{ρ-}).
Thus <d,P_k> is **one of two terms**; a charged physical susceptibility is not directly overlap of d with camera current test span and cannot be declared p_R unless the d′ term and physical operator scaling/normalization are paid. Neutral actual arrow only sees translation invariant component of Va·Wξ⊥ (H/R projections commute translations), so a single charged score is orthogonal exactly.

## 2. True coordinate Ward no-go for nuisance uniform cubic/field proxies

Extend physical drift by q Pφ² (gradient cubic potential), b_{r,H,q}=−KX−rX−uPφ³/6+qPφ²+β_grad+H e0 (β_grad=active spatial gradient-squared, shift-invariant). Under coordinate translation X→X+c e0, exact parameters transform
 q̃=q+uc/2, r̃=r+2qc+uc²/2, H̃=H+rc+qc²+uc³/6.
Original A/B camera ignores zero mode. Thus entire actual finite movie observable F is invariant under this simultaneous parameter/coordinate move, also parity partner by ±c; no Gaussian assumption. At q=0,
 (u/2)F_q+r F_H=0,
 (u²/4)F_qq+ur F_qH+r²F_HH+uF_r=0 (where second derivative exists).
Mean transforms m→m+c so (u/2)m_q+r m_H=1. If actual m_H≠0, cubic perturbation zero-mean calibrated camera response is
 **F_q^cal=F_q−(m_q/m_H)F_H=−2F_H/(u m_H)**.
Hence calibrated uniform cubic potential is exactly confounded with field response in original camera, even interacting active, not independent p. Uniform mass variation remains independent; second relation displays concrete thermal/field nuisance, not a free Wilson p assignment.

## 3. Independent actual passive physical probe Gram, signed field/thermal normalization

At true even passive Gibbs μ, physical s_H=X_f, s_r=−M_f (centered). Cross static spin/thermal susceptibility zero by parity; field derivative S_k>0, mass derivative −Var M_f<0. No active susceptibility sign assumed. Actual E Z bound from virial N=E KZ+r EZ+u E Q/6, Q≥Z². Spin Fisher IBP 1=E X_f∂f U, E(∂f U)^2=K+r+u EZ/2, so S_k≥1/(K+r+u EZ/2). Uniform zero field similarly.

Sharper thermal normalization with actual nonGaussian **mixed gradient Stein test** H_0k=U_0 U_k−U_0k (orthonormal zero and f=√2 cos k directions). Exact IBP E M_f H_0k=∂0∂k M_f=1, and by two derivative IBP
 E H_0k²=E[U00 Ukk+U0k²+U00kk]
 ≤ |r|(K+|r|)+u(|r|+(K+|r|)/2)EZ+u² EQ+u.
Hence actual Var M_f≥1/upper. Independent Bochner bound E(A M)^2=||Hess M||²+E Hess U[∇M,∇M] also coded but looser. Actual Fourier projection counts exact. R5 precise actual passive EZ,EQ via certified previous CV and exact Wick covariance:
 V=Σ s, C2=Σ s², C4=Σ_charge(Σ_{p+q=charge}s_p s_q)^2;
 Eν Z=V, Varν Z=2C2, Eν Q=3V², Varν Q=72V² C2+24C4.
 Directed interval EμZ≤V+CV√(2C2)=6.339568153200208, EμQ≤120.46321290770915, actual binary reference m and u. Not Gaussian substitute.
Strict lower bounds (camera shells K9/18/45, R6 parameter envelope |r|≤.17R² only):
|R|S0|S9/S18/S45|Var M9/M18/M45|
|---|---:|---|---|
|3|.0767431|.0453916/.0322264/.0172323|.00110031/.000974559/.000725727|
|4|.0440314|.0315347/.0245633/.0147686|.000436691/.000400680/.000321214|
|5|.3029037|.0812917/.0469453/.0207033|.00228833/.00199052/.00143159|
|6 package|.0145408|.0128581/.0115244/.0087895|.0000571106/.0000551608/.0000500358|
This is true independently physical passive normalization, not p RG or actual active Schur.

## 4. Actual active positive Dirichlet response Gram, not static susceptibility

For gradient perturbation ∇U_i, solve (A+T)s_i=A U_i (root finite-R domain proved). Exact symmetric Gram
 G_ij=(〈AU_i,s_j〉+〈AU_j,s_i〉)/2=〈A¹ᐟ²s_i,A¹ᐟ²s_j〉
 positive definite for independent U mod constants. Testing equation by U gives D=||A¹ᐟ²U||²;
 **||A¹ᐟ²s||²≥D²/(D+||A^-1/2 T U||²)**,
 since cross between A¹ᐟ²U and A^-1/2 TU is 〈U,TU〉=0. Nonreversible inverse not approximated by passive.

Quantitative actual finite R: field U=X_f, D=1. Centered mass U=M_f−m X_f (m=actual physical mean, fixed at base parameter) has ∇U=F_f(X−m e0), D cross with field zero exactly by translation. This physical probe basis is independent from zero-mean field-derivative Schur, not secretly H′ tuning. Stationary entropy gives true Iρ=E|∇logρ|²=−E div b=TrK+rN+(uN/2)EZ, each real coordinate variance×its Fisher ≥1 (IBP). With n_p=number retained ±k shifts, exact translation covariance trace D=Σ(n_p/2)S_p ≥(Σ √(n_p/2))²/Iρ ≥||F_f||_HS⁴/Iρ. This retains UV contribution and gives substantive actual input lower D. For output lower use strong stationary solenoidality:
 ||A^-1/2 TU||²≤Eρ U²|v|².
Actual EPR≤E β²≤[2*.3565/.6435](Tr K+|r|Kmax EZ) from physical gradient-energy dissipation and ∫|∇φ|⁴≤11Kmax∫φ²|∇φ|². Use global actual radial E Z upper by virial, split z=Z/R≤30 and tail (previous radial exp speed R³ plus score Bernstein |v|≤42R⁴(1+√Z)^3) to bound E U²|v|² explicitly without actual current low-row replacement. For arbitrary normalized coefficient pair, D≥min(1,D_mass), H^-1 TU upper ≤sum individual squares, so λ_min lower of actual response Gram.
Directed numbers:
|R|field response energy lower|mass input D lower K9/18/45|min two-direction response Gram λ among 3 shells|
|3|9.45409e−7|1.00814/.730207/.410741|9.81540e−10|
|4|3.42744e−7|1.52632/1.27358/.815090|1.14439e−9|
|5|6.44391e−8|2.03729/1.78289/1.29487|2.48366e−10|
|6 package|1.54167e−8|2.58843/2.29146/1.78338|4.75828e−11|
Actual active physical response directions are quantitatively independent at finite R (even very conservative). Their Dirichlet orthogonalization is legitimate independent positive normalization but must NOT be identified with actual m_H or static Schur coefficient. Actual static susceptibility can have different sign due noncommuting A,T. Uniform lower matching still unpaid.

## 5. Neutral spin-mass composite geometry and true nonGaussian full-state rank — A hidden sector vs B rank1

Physical G_k=Re[X_-k M_k] with M_k=(φ²)_k/2. At passive s_s^r=−M_k, P_k=−G_k. Let A camera modes a=(1,0,0), b=(−1,−1,0), c=(1,2,0). No ordered camera pair sums to a camera charge, and half-period physical translation along x maps all three A modes→−themselves, so every translation-invariant odd direct A static camera function is zero even in true nonGaussian model. Yet neutral A quartic a+2b+c=0 has partitions mediating q9=(0,±1,0), q72=(±2,±2,0). Four true hidden triads t1=(a,b,(0,1,0)), t2=(b,c,(0,−1,0)), t3=(a,c,(−2,−2,0)), t4=(b,b,(2,2,0)) all in sphere R3–6. Real triad T_t=Re product X. Exact coefficient of T_t in physical composite columns G_a,G_b,G_c:
 C_A=[[1,1,0],[0,1,1],[1,0,1],[0,1,0]],
 rank3, C_Aᵀ C_A−I is PSD (quadratic (v1+v2+v3)^2+v2²). B camera c_B=(2,1,0) has single entirely visible neutral cubic (−a,b,c_B), incidence row [1,1,1], rank1. This algebraic visible rank is not the rank of actual B current test span.

**Actual nonGaussian full-state signed extraction / norm bound:** for triad real cosine coordinates I=(i,j,k), H_I=ρ^-1(−∂_i)(−∂_j)(−∂_k)ρ, passive ρ=μ. Exact Eμ G_l H_I=∂_I G_l= (1/(2√2) for distinct, 1/√2 for repeated)×C_{I,l}. Normalized third gradient Stein tests extract signed positive incidence exactly in actual Gibbs, independent of covariance. Full-state true tests can depend hidden variables; not claiming they are observable detector tests or weighted Va·W span.
Norm bound uses generating identity
 Eμ H(t)H(s)=Eμ exp[U(X)+U(X+t+s)−U(X+t)−U(X+s)].
Mixed degree6 partitions only (2,2,2) Hessian products (6 bijections), (3,3) squared third derivative (9), (2,4) Hessian × fourth (9). No first derivative moments needed. Dirichlet quartic unit cosine derivative bounds |Uij|≤δij(K_i+|r|)+u Z, |Uijk|≤2√2u√Z, |Uijkl|≤4u. Code accumulates labeled partitions with exact shell incidence and directed moments EZ,E Z²,E Z³ (actual passive virial; R5 additionally CV exact weighted chi-square cumulants). For any coefficients v, C_A norm²≥||v||², Cauchy over four exact normalized tests ⇒ full-state Gram λ_min≥1/Σ_score_norm².
Strict actual passive finite-R Gram lower R3/4/5/(6 package) 1.08763e−7 / 3.67201e−8 / 4.88242e−7 / 2.47501e−9; B visible triad variance lower 4.10348e−7/1.31543e−7/2.24912e−6/8.33133e−9. Geometric rank1 direct B cannot identify all physical neutral operator directions. Actual conditional hidden terms can alter B projection; exact full-state signed extraction does not imply actual weighted camera overlap. A neutral physical P_k at finite active g also contains nonGaussian inverse corrections, no automatic incidence transfer.

## 6. Exact weight-free actual current resolvent and physical response after calibration

Write h_s=log(ρ_s/μ_pass), P=P_sol^{ρs}, K=P M_{d²}P (not Laplacian), Ψ=−h_s+d²/2. From earlier weighted identity and ∇h_s=dβ−Vs:
 **pointwise (1+d²)Vs−dVa−d³β=∇Ψ.**
Therefore on solenoidal Hilbert space (I+K)Vs=P(dVa+d³β), inverse spectrum [1/2,1], geometric norm-1/3 expansion (2/3)Σ[(I−2K)/3]^n, no a=1−d² denominator. For physical parameter t, s=∂logρ_s, d′ as in §1. Set J_s′=∂Vs+sVs and J_a′=∂Va+sVa, both δρ_s-solenoidal (differentiated flux). Exact derivative after adding s times base and projecting:
 **(I+K)J_s′=P[d J_a′+d³(β′+sβ)+d′(Va+3d²β−2dVs)−Ψ∇s].**
This is the independent physical mass/field signed-response route rather than change of artificial parity knob. True physical perturbation F_± from §1 gives
 J_a′=½[(1+d)(F_+−∇s_++s_+v_+)−(1−d)(F_-−∇s_-+s_-v_-)].
Fixed physical detector bounded test W (not retuning) signed derivative Eρ_s J_s′·W equals Eρ_s G_W·RHS_unprojected with G_W=(I+K)^−1 P W. Physical calibrated field derivative H′ enters F_± and β′; d′ term separate, cubic/source/Ψ residual retained, no small global d assumption. This is an exact actual nonGaussian operator expression, not yet a signed numerical lower or bound on physical α_R.

### Weighted derivative domain (finite R; extends root H¹ theorem)

Root finite-R score domain proves s_t=(ρ_t/ρ−1)/t→s strongly H¹(ρ), forcing F_t=(ρ_t/ρ)F→F in all fixed polynomial-weighted L² by pointwise compact convergence and uniform finite-R quartic tails (same χ3/χ2 for mass/field). Strengthen to all fixed integer m≥1: for −L†v=δ^-G use test ω v, ω=(1+Z)^m. Exact integration
 〈−L†v,ωv〉=Eρ ω|∇v|²−½Eρ v² Lω.
Actual forward radial Lω≤C_m−c_m(1+Z)^{m+1}. RHS E G·∇(ωv), Young absorption since |∇ω|²/(1+Z)^{m+1}≤4m² (1+Z)^{m−2}. Use bounded concave cutoff θ_M(ω)=M(1−exp(−ω/M)), L θ≤θ′ Lω, ∇θ=θ′∇ω, retain θ′ tail term, pass Fatou; get
 Eρ ω|∇v|²+Eρ(1+Z)^{m+1} v²≤C_m′(||v||²+Eρ ω |G|²).
Apply to s_t−s with G=F_t−F, forcing weighted→0 and prior H¹ convergence, gives weighted H¹ strong tangent, all compact R constants finite. True score v_± polynomial from prior Bernstein, so flux tangent (ρ_t v_t−ρv)/(tρ)=h_t F+s_t v−∇s_t strong weighted L².

For resolvent differentiation avoid dividing by h_s,t: multiply strong pointwise identity at t by density ratio ρ_s,t/ρ_s, and differentiate fluxes. h_s,t(d_t−d)/t=(a/2)(s_{+,t}−s_{-,t}); partners weight a suppresses wrong-law terms. d_t bounded, pointwise convergent; Vs_t,Va_t locally pointwise converge (root elliptic compact regularity) and have common polynomial bounds by actual score Bernstein. For gradient RHS P(h_s,t ∇Ψ_t)=−P(Ψ_t∇h_s,t); actual uniform finite-R log-tail bounds give polynomial Ψ_t and pointwise convergence. Weighted tangent justifies all L² products and projection without separately differentiating P or assuming density ratios uniformly bounded. Hence response formula valid at finite R, no |d|→1 singularity in this route.

**Final scope:** true passive/active independent physical normalization and exact signed response equations, exact obstruction from Ward and charge rank. No actual signed calibrated A projection lower, no actual independent p or uniform T, no Gate D. The geometry and rigorous Gram exclude several mistaken proxies, not produce new critical exponent.
