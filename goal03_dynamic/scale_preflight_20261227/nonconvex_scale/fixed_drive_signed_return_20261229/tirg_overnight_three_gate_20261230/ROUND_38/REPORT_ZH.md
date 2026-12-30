# 夜间并行轮 38：原真实软模 Schur 频率响应的非负 skew penalty；可观测 memory-current 的精确 harmonic extension

**Gate D OPEN。** 原模型、原 zero field fixed drive、冻结相机 / h=.004、确认集完全不变，0 新物理积分。此次从原实际 stationary generator 建立 exact projected resolvent 的正则物理结构：即使实际 stationary measure 与静态 fluctuation χ 相同，隐藏 time-odd current 可通过严格非负的算符 penalty 改变弛豫时钟；同时有效箭头是独立的真正 antisymmetric work。给出 conjugate response 与 fluctuation 可能分离的实际代数判据，并给 B mixed history 的 exact double resolvent 及残差证书。不把这项 projection 算子恒等式冒充 Wilson RG 或实际指数。

## 1. 原真实软 coordinate 在相同 μ 下的 actual symmetric clock 与 skew acceleration

Finite R 原 actual stationary probability ρ。Hilbert L²_0(ρ) 实 centered space（complexification 允许 charge），L=b·∇+V^−1 Δ，写
  S=(L+L*)/2=(1/V)(Δ+s·∇),
  A=(L−L*)/2=j·∇,
S selfadjoint negative，ℰ(f,g)=−<f,Sg>=V^−1E ∇f·∇g；A skew via div(ρ j)=0。S 是**同一个 actual stationary μ 的数学可逆 generator**，不是另一参量被动 Gibbs，也没有改 original model。

Take normalized soft coordinate f=(ψ_e−Eψ_e)/sqrt(S_e), χ_e=V S_e，||f||₂=1, ℰ(f,f)=a_e=1/χ_e. Let P be its rank-one orthogonal projection and Q=I−P (centered space). Finite R f,Lf,L*f∈L² from actual polynomial moments and directional score. Thus offdiagonal P L Q,Q L P bounded finite-rank, compression L_Q=Q L Q on Q maximal dissipative by bounded offdiagonal perturbation and range condition; S_Q similarly selfadjoint. For λ>0 define on Q:
  B=λ−Q S Q >0,
  s_f=Q S f, a_f=Q A f,
  u=(λ−L_Q)^−1(s_f+a_f),
  u0=B^−1 s_f.
B form norm ||g||_B²=λ||g||²+ℰ(g,g). All identities below can be proved by weak energy pairing; no assumption of uniformly bounded global sector ratio B^-1/2 A B^-1/2.

### Exact Schur & positive penalty (fully interacting)

Projected autocorrelation Abel resolvent
  G_λ=<f,(λ−L)^−1 f>
satisfies Schur
  G_λ=[λ+a_e−<s_f−a_f,u>]^−1 .
Use exact energy for u:
  <s_f+a_f,u>=||u||_B² (skew vanishes).
Then hidden memory
  <s_f−a_f,u>=2<s_f,u>−||u||_B²
               =<s_f,B^−1 s_f>−||u−u0||_B² .
Define
  d_λ=a_e−<s_f,B^−1 s_f>,
  P_λ=||u−u0||_B²≥0.
d_λ≥0 genuinely: d_λ=ℰ(f+u0,f+u0)+λ||u0||², minimizing among f+Q lifts. Also d_λ≤a_e. Therefore
  **G_λ = 1/(λ+d_λ+P_λ),**
  **G_λ^sym= <f,(λ−S)^−1f>=1/(λ+d_λ).**               (1)
The actual nonreversible skew can only reduce **Abel covariance resolvent** relative to its own symmetric generator reference, even with arbitrary hidden nonlinear memory; not claiming pointwise autocovariance or spectral gap ordering everywhere. True extra damping P_λ is nonnegative and exact. Not derived by truncating memory to Markov drift.

Moreover
  u−u0 = (λ−L_Q)^−1[a_f+Q A Q u0]
       = (λ−L_Q)^−1 Q A(f+u0).
Thus P_λ measures dissipative energy of actual hidden response to skew current on the *symmetric optimal lift*, including direct soft current a_f and hidden A on u0. Even if direct active component A f=0, hidden skew can accelerate covariance via Q A u0; conversely if Q A(f+u0)=0, then P_λ=0 exactly. Formula (1) identifies what would be needed to prove actual physical clock equality/difference independent of observed camera arrow.

For actual independent Abel half-clock (λ G_λ=.5 by definition at λ=λ_half), exact
  d_λ+P_λ=λ ,
therefore if λ≫1/χ_e (actual covariance relaxation much faster than χ), necessarily P_λ≥λ−1/χ_e ∼λ. This is an exact actual hidden skew-memory penalty requirement, not just qualitative active current. At same μ, symmetric reference has G_sym≥1/(λ+1/χ), hence cannot have such fast half-clock. True z, χ scale still unproved, but strongly narrows what an asserted clock in original fixed-drive model would entail.

## 1. 原 physical conjugate response 对 fluctuation susceptibility 的 exact extra term

Consider mathematical infinitesimal conjugate field source +h e in original physical drift (linear response definition only, no alternate protocol or actual field run). Stationary impulse response for ψ_e:
  R_e(t)=E_ρ [∂_e P_t ψ_e] =−E_ρ [s_e P_t ψ_e].
True S f = s_e/(V sqrt S_e) (coordinate linear). Abel response
  ℛ_λ =∫_0∞e^−λt R_e(t)dt,
so
  ℛ_λ/χ_e=−<S f,(λ−L)^−1 f>.
Since R_λ f=G_λ(f+u),
  ℛ_λ/χ_e = (a_e−<s_f,u>)/(λ+d_λ+P_λ)
              = **(d_λ−c_λ)/(λ+d_λ+P_λ)** ,
  c_λ=<s_f,u−u0>,  |c_λ|≤sqrt[(a_e−d_λ)P_λ].             (2)
This is an exact non-selfadjoint FDT-correction parametrization with positive damping and signed response cancellation **separately**. For reversible reference A=0, P=c=0, ℛ^sym/χ=d/(λ+d), as true FDT. For actual L, antisym penalty may reduce clock and separate susceptibility beyond simple covariance.

Consequences conditional on true χ→∞:
- if independently establish λ≤C d_λ and P_λ=o(d_λ²/a_e) (or explicit small absolute factor), then ℛ_λ≥c χ_e, so physical conjugate response diverges same scale as fluctuation susceptibility at that frequency. This suffices for true **physical response** criticality on a given regular family, not just static variance.
- conversely if d_λ comparable actual λ+d and actual conjugate response stays small despite χ, either P≫d/(...) dilution or |c|≈d requires **P_λ≥c d_λ²/a_e**. Thus discrepancy is precise hidden skew-memory debt, not numerical finite-box noise.
- Actual cut original zero-field response still unmeasured at growing scales; cannot use previous independently calibrated field branch as same P,d,c values. ℛ definition is a mathematical tangent on original stationary law; no physical sample.
This directly connects first guard (“true physical response, not only χ”) to actual force/current mechanisms. It uses no phase-space equilibrium approximation.

## 2/3. General actual polynomial camera subspace: symmetric damping and antisymmetric current are separated by an exact harmonic extension

Let P finite-dimensional orthogonal projection in actual L²_0(ρ) onto any smooth measured-latent polynomial subspace (e.g. original 3-mode linear and selected charge-balanced quadratic products, orthonormalized under real actual μ; not assume Gaussian orthogonality). Q complement. Define true observed resolvent G=P(λ−L)^−1P and inverse on P
  ℰ_L(λ)=P(λ−L)P − P L Q(λ−Q L Q)^−1 Q L P .
For f∈P, define actual harmonic extension
  ℒ_f = f + u_f, u_f=(λ−Q L Q)^−1 Q L f ;
Q(λ−L)ℒ_f=0 exactly. Symmetric optimal extension ℒ_f^0=f+u_f^0, u_f^0=(λ−Q S Q)^−1 Q S f. No Markovian closure; all hidden dynamic dependence in lifts.

Then for f,g∈P,
  <f,ℰ_L g>=<ℒ_f,(λ−L)ℒ_g>
    = λ<ℒ_f,ℒ_g>+ℰ(ℒ_f,ℒ_g)−<ℒ_f,Aℒ_g>.
Therefore symmetric effective damping part
  **sym ℰ_L = ℰ_S + ℘_λ**,
  <f,℘_λ g>=λ<u_f−u_f^0,u_g−u_g^0>+ℰ(u_f−u_f^0,u_g−u_g^0),
℘_λ positive semidefinite (variational orthogonality of symmetric lift). The antisymmetric part is exactly
  **J_λ(f,g)=<ℒ_f,Aℒ_g>=E[ℒ_f j·∇ℒ_g]**,
  ℰ_L−ℰ_L^* = −2 J_λ.
These identities are exact finite R for original interacting model. No same-normalized clock assigned to different charge sectors; translation and inversion make exact block decompositions when P chosen charge complete. Physical coupling strength and memory renormalization now separated into actual positive damping matrix versus signed observed current matrix. At matrix level
  **G−G^* = 2 G^* J_λ G.**                               (3)
This is the actual Laplace two-time arrow in projected polynomial cross correlations. Nonzero J_λ ⇒ at least one time/observable correlation direction differs from reversal. The converse J_λ=0 for all λ ⇒ those two-time tests symmetric; not all history arrow (higher tensors may carry it). This is not Wilson spatial RG and does not determine scaling exponent by the identity alone.

If A inside P is skew current without hidden coupling, damping penalty may vanish while observable J nonzero; if instantaneous projected A=0, J can still be generated by actual hidden lifts. Thus time-arrow kernel is **not determined by symmetric damping matrix** even for same stationary μ; the original C2/C3 mechanism requires actual critical decay/amplitude of these kernels, not merely a generic projection theorem.

## Gate 2. 原 B protected mixed response 的 two-resolvent exact form

For true original cos modes f=ψ_i,g=ψ_j,c=ψ_c, ROUND10/31:
  D(t,s)=<f,P_t(c P_s g)>−<g,P_t(c P_s f)> (stationary real pairing).
Double Laplace transform (physical λ,μ>0):
  Dhat(λ,μ)=<R_λ^* f, M_c R_μ g>−<R_λ^* g,M_c R_μ f>,
R_λ=(λ−L)^−1. Actual b, c finite moments, Lp contractions justify integrals. Mixed derivative M(t,s)=<L* f,P_t(c P_s Lg)>−swap; double transform precisely
  Mhat(λ,μ)=
    <(λ R_λ^*−I)f, M_c (μ R_μ−I)g> − swap .
Because R L=λR−I, this includes exact endpoint/subtraction terms (no assumption that bare curl persists at large t).
At λ=μ, Dhat is cross-antisym of R_λ M_c R_λ. Since R−R*=2R* A R:
  R M_c R−R* M_c R*
     = 2R* A R M_c R + 2R* M_c R* A R.
Thus original mixed cubic Laplace arrow receives current work **on either side of the middle-mode insertion**. It cannot be encoded by simply a single effective Markov A on measured modes; inserted ψ_c can connect different charge sectors and hidden lifts. (Formally products in Lp finite for these functions; finite R all true moments, bounded approximants if needed.) A quartic analog would have three propagation intervals/current insertions and the extra pair-power choices (not assumed dominated by phase).

For actual fixed h=.004R², a nonzero Dhat at one real λ,μ does not imply sign of D(h,h) or rectangle; inverse time transform can have cancellations as earlier counterexample. This is a route for rigorous frequency-domain computation with actual z measured independently, NOT a substitution of cadence.

### Practical analytic residual certificate for exact resolvent-based validation

For any candidate finite-dimensional polynomial approximate hidden lift ~ u_f (or other function with verified generator residual), set
  r_f=(λ−Q L Q)~ u_f−Q L f.
True δu= ~ u_f−u_f = (λ−L_Q)^−1 r_f. Energy with actual μ:
  ||δu||_B²=<r_f,δu>≤||r_f||_{B^-1} ||δu||_B,
  ||δu||₂≤||r_f||₂/λ.
In particular approximate Schur evaluation ~ D_{fg}=<f,(λ−L)(g+~ u_g)> has
  **| ~ D_{fg}−D_{fg}| ≤ ||Q L* f||₂ ||r_g||₂/λ .**
This provides a deterministic residual/error budget for original polynomial resolvent lifts (must use actual stationary moment norms, not surrogate Gaussian). When inverse small matrix D is well-conditioned under interval bounds, use matrix perturbation to transfer to (3)'s two-time arrow. For mixed B double transform, approximate R functions likewise; isolate M_c by clipping c to bounded ±M only within error calculation: L² residual bound yields product error ≤M times L² errors and norms, original removed tail bounded by Hölder and actual Lp contractions ||R_λ b||_p≤||b||_p/λ (ROUND31 score moments and ROUND28 Q moments for b/b*). Thus no polynomial infinite hierarchy has to be solved *exactly* if true error certificate available, but current saved stationary data do not yet pay the true residual, especially at λ~critical λ_R. No physical acquisition or inverse-Laplace claim.

## 3. 对冻结 Jp vs J² 机制的正确 algebraic 对照

Equation (3) actual signed matrix J_λ depends both on physical breaking A and hidden response lifts ℒ_f. A reversible observation mixing (the frozen Phase02 p direction) can change lifts or observable basis without itself having time arrow; irreversible A then paired with changed lift supplies mixed term. To claim actual g_J p leading one must evaluate that signed change of J plus contribution of **pure active deformation of lifts** (can supply J² even when direct P A P zero). In fixed-reference analytic perturbation, if the p shape/basis derivative is computed consistently, mixed coefficient is derivative of <ℒ_f,A_1 ℒ_g> in p; pure g² comes from derivatives of lifts and invariant measure under g, not automatically absent. Actual μ changes with physical parameters, so any perturbation across g,p must first map to common reference density and include that derivative; here exact formulas only at actual fixed μ. This is in agreement with frozen one-loop picture, but not an actual RG exponent or a claim pure J² excluded. ROUND27 extra A pair-power terms and ROUND34 attenuation audit remain.

**结论**：actual symmetric/antisymmetric projected resolvent exact decomposition, positive hidden skew damping penalty and independent conjugate-response signed correction sharpen Gate1/3; actual B double-frequency current insertion/residual provides precise Gate2 route, not original fixed-lag certification. 三关仍 OPEN，零新物理积分、确认集封存。