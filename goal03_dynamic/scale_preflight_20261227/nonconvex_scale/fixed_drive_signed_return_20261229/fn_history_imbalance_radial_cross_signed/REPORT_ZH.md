# True M1 imbalance/radial joint finite-gap propagation: cross-charge passive radial feedback is a signed current/parity source, not standalone norm

Original fixed drive M1, actual sharp cutoff, common b=(1,1,0),c=(1,2,0), difference d=c−b, sum k=b+c (retained when R≥4). True actual nonreversible stationary law ρσ for drive sign σ; h=.004 unchanged. Audit root tirg_actual_power_imbalance_cross_charge: thermal H2 cross A_± has one power in each mode (not two); E_b A_±=E_c A_±=A_±, hence cancels exactly in imbalance. Pure-low cross S_b S_c same. Kinetic LD=−63D+27W, LW=−63W+27D+4; active displayed source coefficients agree earlier. No physical acquisition.

Set D=S_b−S_c, W=S_b+S_c, A=A_++A_− (actual cross-charge passive thermal scalar). Write true generators
 LD=N_D (full exact imbalance formula, no explicit A term),
 LW=N_W+γ A, γ=−2u.
Here N_D and N_W include common potentially compensated mass and all rest, no claim statistically independent of A. A is real, inversion-even, fixed charge pair; do not replace by Gaussian. Centering D,W,A as needed leaves signed stationary correlations unchanged. Define F_bc(t)=½(〈D,P_t W〉−〈W,P_t D〉). Actual T=(L−L†)/2=v·∇.

## 1. Two exact original-time signed rearrangements

Differentiate true same-box correlator (not Taylor extrapolation):
 2 F'_bc(t)=〈D,P_t LW〉−〈W,P_t LD〉.
Move L to first argument in first term and use adjoint semigroup in second:
 **F'_bc(t)=½〈LD,(P_t−P_t†)W〉−〈TD,P_t W〉.** (1)

Thus no standalone A forcing enters direct imbalance row even at arbitrary reached time. W propagation still depends on actual radial feedback. Alternatively add/subtract 〈LW,P_t D〉, using L†−L=−2T on second:
 **F'_bc(t)=½(〈D,P_t LW〉−〈LW,P_t D〉)−〈W,T P_t D〉.** (2)

In (2), substitute actual LW=N_W+γ A. Define C_{D,A}(t)=〈D,P_t A〉−〈A,P_t D〉, same for N_W. Since F_bc(0)=0,

 **F_bc(h)=γ/2 ∫_0^h C_{D,A}(t)dt
 +½ ∫_0^h C_{D,N_W}(t)dt−∫_0^h〈W,T P_t D〉dt.** (3)

This is a useful exact definition of explicit radial cross contribution: γ/2 times a true signed two-function antisym correlation, not a one-sided ||A|| cost (and not a perturbation of dynamics). All terms propagate with same real original generator, including A inside P_t. The remaining current term may include cancellations with this one; no unique physical additive KL component is asserted.

Another exact split via stationary-current Duhamel:
 F_bc(h)=−∫_0^h〈T P_{h-s}D,P_sW〉ds.
Replace P_sW=W+∫_0^s P_u(N_W+γ A)du. Explicit cross term in THIS representation is
 −γ∫_{0≤u≤s≤h}〈T P_{h-s}D,P_u A〉du ds.
It is always paired with true current on reached imbalance, but this one-sided split is not the same contribution as (3); do not conflate. (3) has stronger individual parity zero below.

D radial derivative relation Γ(D,A)=0 because E_b A=E_c A; Γ(W,A)=2A. Thus angular ratio R=S_b/W has Γ(R,A)=−D A/W². Cross potential contribution to LR=+u D A/W², not generally zero: it vanishes at D=0, not for arbitrary actual conditional ratios. This precisely explains residual radial weighting in previous angular bridge. All algebra pointwise.

## 2. Actual parity payment of radial cross correlation at fixed nonzero drive

Labels σ=±, original stationary ρσ and physical F=gβ. Use ρ_s=(ρ_++ρ_-)/2,d_par=(ρ_+−ρ_-)/(ρ_++ρ_-), G=Π_grad(d_par F), ℓσ=log(ρσ/μ). Since D,A both inversion-even, C_{D,A} same for both drive signs. Define Qσ,t=Pσ†_t−P_{−σ,t}=2∫ Pσ†_{t-u}(∇ℓσ·∇)P_{−σ,u}du. This true cross-sign mismatch has no bare active drift difference. Hence exact single-gap parity telescope, using densities' difference under sign swap:

 C_{D,A}(t)=Σσ σ〈d_par,D Pσ,t A〉ρ_s − (1/2)Σσ〈D,Qσ,t A〉ρσ.

With Z_{σ,t,u}= (Pσ,t-u D) ∇P_{−σ,u} A, same actual gradient/adjoint identity as prior full movie:
 〈D,Qσ A〉ρσ=2∫〈((1+σd_par)G+σ∇d_par), Z〉ρ_s
 =2∫〈d_par,F·Π_grad((1+σd_par)Z)−σ div_{ρ_s} Z〉ρ_s.
Thus

 **C_{D,A}(t)=〈d_par, Σσ σ D Pσ,t A
 −Σσ∫_0^t [F·Π_grad((1+σd_par) Z_{σ,t,u})−σ div_{ρ_s} Z_{σ,t,u}]du〉ρ_s.** (4)

This proves explicit radial cross contribution in (3) separately vanishes when d_par=0 (pure-odd true stationary partner); every term contains actual physical parity pairing, no 1/(1+σd_par). No small-h expansion and no extra leg measurement. It does NOT establish the same contribution is of Jp order: actual observed p_B quotient of this specific source and relative joint norm still unpaid. The previous full movie sum/difference source quotient applies to polynomial observed tests; here A involves hidden field, so cannot assume its p_B projection. Need actual source residual overlap or charge/thermal covariance property. Domain finite-R polynomial source and true stationary moments; if some reached derivative/divergence is not L², retain weak localized identity with all terms, no finite fee asserted.

## 3. Exact signed low-span Schur memory: radial A cross always paired with dressed true imbalance current

Choose P orthogonal projection in true L²(ρ) onto centered D,W, Q=1−P. They are linearly independent by full support; possibly not orthogonal, formulas bilinear in fixed coordinates. Set H_A=Q A, F_D=QL D, F_W=QL W=B_W+γ H_A, B_W=QL N_W. Actual adjoint G_i=QL† i=F_i−2Q T i. For z>0 real R_z=(z−QLQ)^−1 when compression defined (finite-rank off-block bounded if D,W in domains L,L†; actual quartic tails and score domain as previous report). Then exact Schur memory Σ_ij=〈G_i,R_z F_j〉.

In antisymmetric Σ_DW−Σ_WD, isolate γ H_A contributions using *same forward coefficient* in reverse G_W (difference −2QTW retained). Pure radial term in W-W entry never contributes. Cross antisymmetric radial contribution is

 γ[〈F_D,(R_z−R_z†) H_A〉−2〈QT D,R_z H_A〉].

Use R_z−R_z†=2 R_z† Q TQ R_z and real skew T, to obtain exact

 **(Σ_DW−Σ_WD)_A = −2γ〈Q T(D+R_z F_D),R_z H_A〉.** (5)

This is true *dressed imbalance* current, with no standalone symmetric passive cross source. The lifted D+R_z QLD retains all hidden feedback. One must not assume its Q part small or replace by D. Pure symmetric equilibrium T=0 cancels (5) individually. For genuine active parity d_par=0, crossing both signs with same ρ and P, Lσ†=L−σ, yields cancellation in sign-averaged antisym memory: G_D^σ=F_D^{−σ}, R_{−σ}=Rσ†, H_A common, so γ[〈G_D^σ,Rσ H_A〉−〈H_A,Rσ F_D^σ〉] changes sign under σ→−σ. At d_par≠0, stationary projections differ with sign; (4) safer than assuming same Q in both arms. Formula (5) is per actual arm, not an averaged projection shortcut.

Time kernel version let K_t=e^{t QLQ}, K_t† adjoint restricted Q. Then exact K_t−K_t†=2∫_0^t K_{t-s}† QTQ K_s ds. Same signed cross memory

 **−2γ[〈QT D,K_t H_A〉 +∫_0^t〈QT K_{t-s}F_D,K_s H_A〉ds].**

No high-shell approximation; Q contains both low hidden k and all other states. True Q contraction alone gives absolute price ≤2|γ| ||H_A|| (||QT D|| +∫||QT K_{t-s}F_D|| ds) when those norms finite. A sharper relative price should pair these true current-reached sources with H_A before absolute; sign-specific cancellation already built in. This is **not full F_h**: direct PLP and true low 2×2 resolvent denominator remain, so symmetric radial cross can alter low propagation even when memory numerator cancels. As in earlier sum-leg rank-one analysis, no claimed uniform determinant bound beyond basic accretivity z>0.

## 4. Stationary conditional radial coupling and what remains

Previous exact size-biased identity projected current radial covariance Cov(R,TW|W)=−W Cov(R,μ_c|W)+Cov(R,Bsum|W)−2W ∂_W E[R|W]. Cross A contribution inside Bsum equals γ Cov(R,A|W). No symmetry forces this conditional covariance to zero: A is balanced in low degrees but even and neutral; actual hidden thermal charge correlates with R. Formula (4) pays its signed propagation as a whole, rather than deducing smallness from angular cancellation in LD. Need actual relative control on (4)/(5) with independent physical p_B J_B or a specific bound on true conditional thermal covariance and nonradial reached/current arms. No numerical/simulation evidence added. This is genuine fixed-drive finite-h structural cancellation, not complete movie K_t, uniform physical critical scale, or Gate D.
