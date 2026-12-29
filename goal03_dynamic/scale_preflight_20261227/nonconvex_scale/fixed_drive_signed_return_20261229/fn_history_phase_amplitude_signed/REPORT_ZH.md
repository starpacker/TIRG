# Actual degree-four two-frame common phase-amplitude arrow: exact increment reduction, second-order cancellation and native homogeneity

Original M1 actual fixed drive, original common b,c linearly independent charges, unchanged h=.004 and detector. Source-only. Audit root tirg_actual_common_two_frame_degree4 classification and develop true finite-gap signed source. No new data.

## 1. Audit finite basis and detector correction

Translation phases independent for b,c (map spatial translations onto two phase circles by independent charges); invariant degree≤4 polynomials built from equal-mode quadratic two-time invariants S^0,S^1,C=Re(X0 bar X1), A=Im(X0 bar X1). Spatial inversion conjugates, eliminating odd A; two A even under time reversal. Only Δ_i W_j, Δ_i C_j remain in time-odd even sector. Stationarity kills W_iΔ_i and symmetric cross W_bΔ_c+W_cΔ_b. Therefore five raw expectation directions as root (spanning; no claim linear independence after dynamics). Gaussian detector correction for T_ij off-diagonal noise independence exact; for i=j, E|X+N|²(X+N)=(|X|²+2ν)X, equal two frames cancels. F_i,j raw signed power also unchanged. No substitution of latent variance for observed test norm.

Let T_ij(h)=E[(S_i0−S_ih) Re(X_j0 bar X_jh)] (raw expectation), F_ij=E[S_i0 S_jh−S_j0 S_ih], F_ii=0. Because 2 Re(X0 bar Xh)=S0+Sh−|Xh−X0|² and stationarity,
 **T_ij=F_ij/2−R_ij/2, R_ij=E[(S_i0−S_ih)|X_jh−X_j0|²].** (1)
So the four new tests are jointly equivalent to one known power direction and four signed cubic increment moments (not four unrelated phase slopes). Applies to actual latent, and detector-corrected expectation same (observable norm separate).

## 2. True stationarity cancels BOTH first and second time derivatives of signed increments

Hermitian complex inner product 〈f,g〉=Ebar f g; S=(L+L†)/2 actual stationary symmetric generator, T=(L−L†)/2=v∇ skew. f=X_j, M=multiplication by S_i. Root C(h)=Re〈f,[P_h,M]f〉=−T_ij. All derivatives are actual right derivatives at h=0 (on smooth form/generator domain; polynomial stationary moments and score as needed, or localized identities).

Let K=[S,M] skew, A=[T,M]=multiplication TS_i selfadjoint. Kf=(S S_i) f+2Γ(S_i,f), Γ(S_i,f)=δ_ij f in normalized real quadratures (Γ(f,bar f)=1). Then
 C'(0)=〈f,A f〉=E S_j T S_i=−F_ij'(0)/2.
This follows from stationarity and current skew.

C''(0)=Re〈f,[L²,M]f〉=Re[〈L† f,(K+A)f〉+〈f,(K+A)Lf〉]
 =2Re[〈Sf,A f〉−〈Tf,Kf〉].
Use Re(bar f Tf)=TS_j/2, Re(bar f Sf)=SS_j/2−1, Re〈Tf,f〉=0, E T S_i=0. Thus
 C''=E[(TS_i)(SS_j)−(SS_i)(TS_j)].
Meanwhile F_ij''=〈S_i,(L²−L†²)S_j〉=2E[(SS_i)(TS_j)−(TS_i)(SS_j)].
Hence **T_ij'(0)=F_ij'(0)/2 and T_ij''(0)=F_ij''(0)/2 for all i,j.**
In particular same-mode T_ii value/first/second slopes all zero; off-diagonal new increment combination R_ij has value, first AND second derivative zero. If third derivative locally bounded, R_ij=O_R(h³). This is exact actual stationary cancellation, no weak drive expansion; it does not price h=.004 remainder or give R-uniform critical bound. Only R terms may bring independent degree4 direction beyond F at orders≥3 in time.

## 3. Exact full finite-h R_ij: quadratic prediction differences and conditional diffusion covariance

For real/complex actual stationary semigroup, signed correlation C_{f,g}^{anti}=Re〈f,P_h g〉−Re〈g,P_h f〉=2∫₀ʰ Re〈P_{h-s} f,T P_s g〉ds (actual Duhamel P−P†, move adjoint to first test).
R_ij=F_ij+2 C_{X_j,S_iX_j}^{anti}. Define true reached a=P_{h-s} S_i, A=P_s S_i, b=P_s X_j, c=P_{h-s}X_j. True product defects
 K_j(s)=P_s S_j−|b|²,
 K_ij(s)=P_s(S_i X_j)−A b.
These are actual conditional covariance (joint future given full state), not conditional camera Markov model. Apply Duhamel and substitute:
 R=4∫ Re E[a bar b T b+bar c T(A b)]ds
   +2∫〈a,T K_j〉ds+4∫Re〈c,T K_ij〉ds.
Use T skew and time swap s↔h−s on second product term to get 4∫Re E[a overline(b−c) T b]. Average with its swapped form and integrate T|b−c|² against a. Exact

 **R_ij(h)=∫₀ʰ E[−(T a)|b−c|²
       +2 Re((a−A) overline(b−c) T c)
       −2 (T a) K_j−4 Re(overline{T c} K_ij)]ds.** (2)

This preserves signed current and true propagation. Product contribution now quadratic in differences of *reached* predictions at two times, no separate O(S_i S_j) force/current. All signs verified by T skew and real Hermitian symmetry.

Product covariance exact from stationary semigroup product rule:
 K_j(s)=2∫₀ˢ P_{s-r} Γ(P_r X_j,overline{P_r X_j}) dr,
 K_ij(s)=2∫₀ˢ P_{s-r} Γ(P_r S_i,P_r X_j) dr.
For K_j subtract constant 2s (E T a=0), leaving only actual gradient defect from initial Γ(f,bar f)=1.
For K_ij split 2 δ_ij s P_s X_j plus reached covariance defect:
 K_ij−2δ_ij s b=2∫ P_{s-r}[Γ(P_rS_i,P_r f)−δ_ij P_r f]dr.
Baseline coupling Re〈T c,b〉=Re〈T c,b−c〉 (skew), so even retained noise baseline has true prediction difference. Equations (2)–(3) exact at h, no small-time expansion.

Actionable conditional increment fees: let Δ_f(t)=||f(X_t)−f(X0)||_p for actual stationary true process. By semigroup/Jensen, ||b−c||_p≤Δ_f(|h−2s|), similarly a−A; and
 ||K_j(s)||_p≤||X_j(X_s)−X_j(X0)||_{2p}²,
 ||K_ij(s)||_p≤||S_i(X_s)−S_i(X0)||_{2p}||X_j(X_s)−X_j(X0)||_{2p}.
For last inequality conditional covariance is bounded by conditional square increments relative initial state and conditional/outer Hölder. These are actual increment moments and reached directional currents T P_sS_i,T P_sX_j, not hidden entire field norm. Centered noise baselines above may improve signed payment. Forward/reverse Dynkin difference also bounds these short-time increments through true directional T and diffusion with symmetric radial drift canceled, as fn_history_actual_mass_increment_high_covariance. However h=.004 fixed and actual critical time scale not established; no increment smallness assumed. To achieve p_B J_B need real *relative* current × increments or signed product covariance cancellation, not just absolute current norm.

## 4. Native phase-amplitude message defect: summing powers cancels both hidden active legs at initial source

Root true T_ij commutator:
 C=∫ Re E[bar a b T S_i +bar a Γ(S_i,b)−b Γ(S_i,bar a)]ds,
 a=P†_{h-s} X_j,b=P_s X_j.
Γ(S_i,b)=E_i b, E_i=x_i·∇i. Therefore message bracket identically
 bar a (E_i−δ_ij)b−b(E_i−δ_ij)bar a.
This removes degree-(δ_ij) homogeneous initial amplitude component before abs. Actual reached defect obeys
 (E_i−δ_ij)P_t X_j=∫ P_{t-r}[E_i,L]P_r X_j,
and reverse separately. Initial defect [E_i,L]X_j=(E_i−δ_ij)b_j. Individual amplitude tests may retain cross mixed charge, but SUM T_bj+T_cj uses E=E_b+E_c, total W and degree1 initial X_j. Decompose actual field φ=φ_L+φ_H where L contains b,c only. In true native drift b_j all degree-one selected terms commute with E−1: bare mass and kinetic, mixed H² L quartic including cross thermal A±, and mixed active H×L including BOTH visible diff and hidden sum active triangles. Pure selected-selected β output to ±b or ±c impossible since independent charges. Exact initial source

 **[E,L_σ] X_j = (u/6) P_j(φ_H³) −(u/2)P_j(φ_H φ_L²) −(u/3)P_j(φ_L³) −σ g β_{HH,j}.** (4)

All terms original actual, no hidden coefficient correspondence assumed. Individual i defect: H2 force (-u/2 Σ_{l=±b,±c}h_{j-l} X_l); multiplying E_i−δij gives +u/2 cross-mode term for i=j, −u/2 same cross-mode term for i≠j, hence sum cancels. Same raw degree1 cancellation of direct active triangles with opposite coefficients in individual i pieces. This is concrete suppression mechanism for two summed amplitude directions unlike bare phase slope. Outside-coordinate force, diffusion commutator and full reached state dependence retained at later times. No claim degree defect remains small.

## 5. Exact actual parity bridge for phase-amplitude, conditional source remains

For f=X_j odd under global sign, M=S_i even, C symmetric under changing drive sign by field inversion. Let a=Pσ†_{h-t}f,b=Pσ_t f, A=P−σ,h−t f and Δ=a−A. Average signs under true ρ_s,d. In real Hermitian expression, under (σ,t)→(−σ,h−t), Re(bar A b) symmetric, gradient bracket antisymmetric. Thus no-Δ Va and unweighted gradient terms cancel (same variable mass proof). Remaining direct Vs with Q_t=½Σ Re(bar A b)∇S_i and d-weighted gradient difference, plus Δ mismatch. Combine Δ terms by actual ρσ IBP:
 Re E[barΔ b T S_i +barΔ Γ(S_i,b)−b Γ(S_i,barΔ)]
 =Re〈Δ,[Lσ,M]b〉.
Time derivative of 〈Δ,S_i b〉 gives exact
 **∫ Re〈Δ,[Lσ,M]b〉dt
 =2 Re∫₀ʰ〈∇ℓσ·∇P−σ,u f, [Pσ,h−u,M]f〉ρσ du.**
Same root variable mass commutator cancellation; no L S_i norm or derivative Δ remains. Here
 [P_t,M_{S_i}]f(x)=E^σ_x[(S_i(X_t)−S_i(x)) f(X_t)]
 =(P_t S_i−S_i)P_t f+2∫PΓ(P S_i,P f).
This pairs true parity gradient with conditional amplitude-increment/phase prediction. Use own-arm adjoint, (1+σd)G+σ∇d weighted score and actual Hodge projected IBP to express as d pairing (real part). For total W amplitude, message common selected degree-one piece cancels as (4); no bare sum/diff mixed active norm in initial defect. Other full low feedback, phase prediction, hidden conditional co-variance persist. Full B movie p_B source quotient not automatically paid by these charge constraints.

Conclusion: two-frame basis beyond F now reduced to actual signed cubic increments with extra exact two-time-order cancellation; exact finite-h quadratic reached-increment/current-covariance source and native summed phase amplitude homogeneity cancellation. Actual uniform relative p_BJ_B at frozen .004 still unpaid, as are higher-degree/full-film tails. No acquisition or Gate D.
