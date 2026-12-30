# 夜间并行轮 46：原五帧条件 KL 的全幅值可收敛严格双侧矩层级；R3 排序的 cadence 鲁棒性

**Gate D OPEN。** 0 新物理积分。本轮正面攻第二关：在真实有限 R 原 Gaussian detector 上，消除 weak-SNR 与有限阶 Hermite 假设，建立可计算的、直接针对共有镜头之外的 KL 差额的变分下界 + 残差上界。整个体系不需高维 log-density 积分、不会从两个完整 KL 相减造成 catastrophic cancellation。另证明此前 R3 条件严格排序在正的物理帧距邻域内稳定（保留全部原有数学/统计条件；不更改冻结帧距，不等于多临界尺度）。原零场固定驱动、确认集不变。

## 2. 真实有限 R Gaussian movie：任何给定幅值的 likelihood Hermite series 都严格收敛

把原固定 covariance Gaussian noise whiten，观察 Y=Z+G，G~standard Gaussian γ，Z 为真五帧 latent movie after physical raw measurement and whitening. Readout linear operator per frame W_C (finite fixed norm L_R), all observed nonzero Fourier directions mean0 due actual stationary translation. No assumption that signal-to-noise is small.

ROUND29 original actual aggregate quartic Q stationary tail P(Q>Q0+t)≤C0 exp(−ζ_R t), ζ_R=V/288, eventual R (fixed finite R analogous Foster constants with actual finite mode count). Z²≤L_R² Σ_{i=0}^4 sqrt Q_i and Z⁴≤5 L_R⁴ Σ Q_i. Stationarity and time Jensen, no independent frames:
  M_λ=E exp(λ||Z||²)≤E exp(s sqrt Q), s=5λ L_R².
Using s sqrt Q≤ζ_R Q/2 + s²/(2ζ_R), E exp(ζ_R Q/2)≤(1+C0) exp(ζ_R Q0/2), obtain
  **M_λ≤(1+C0) exp[ζ_R Q0/2 + (5λ L_R²)^2/(2ζ_R)] <∞**
for any fixed λ>0 (explicit conservative upper). Also E exp(a_R||Z||⁴)<∞ if 25 a_R L_R⁴≤ζ_R/2. All actual latent moments exist. This does NOT imply normalized critical latent exponential moments uniform in R; this proof is primarily finite R.

Write likelihood relative γ:
  L(z;y)=E exp(z y·Z−z²||Z||²/2), complex z.
For any radius r>1, Gaussian L^p (p finite≥2):
  sup_{|z|=r} ||L(z)||_{L^p(γ)}
      ≤ M_{(p+1) r²/2},
since fixed latent exponential norm = exp([p(Re z)^2−Re(z²)]||Z||²/2) and Minkowski. Thus L(z) entire as L^p-valued function, exact Hermite coefficients
  L_n(y)=Σ_{|α|=n} E[Z^α] H_α(y)/α!.
Cauchy geometric bound at actual amplitude z=1:
  **|| L(1)−Σ_{n=0}^D L_n ||_p ≤ M_{(p+1)r²/2} r^−D/(r−1).**        (1)
Forward/reverse and shared marginal likelihoods all obey same bound (reversal permutation, marginalization). No low degree leading-term assumption, no Wick substitute. Direct physical tensor moments can be certified by any authorized deterministic/replay method, including existing actual data with honest moment enclosures. Worst-case M from aggregate moments can be huge for low detector noise; this is a completeness certificate, not a claim this blunt bound makes the existing high precision R3 Hodge estimator cheaper. ROUND35 small-detector finite-degree asymptotic theorem remains much more efficient in its actual regime.

True likelihood ratios p,q,p_S,q_S (joint/shared, forward/reverse) all ≥c>0 by Jensen and mean0,
  c=exp[−.5 E||Z||²] (can use any safe smaller common lower).
Quartic exponential tail also yields each ratio ≤C_R exp(C_R'||y||^(4/3)), by Young y·Z≤a_R||Z||⁴+C_a||y||^(4/3). Thus products with Gaussian base have finite positive quadratic exponential moments at fixed R. Useful for exact polynomial density below.

## 2. Exact positive conditional KL numerator and finite-amplitude residual hierarchy

Original A/B same shared noisy movie S; extra different E. As previous ROUND35:
  Δ_C=I_C−I_S=E_{P_S}D(P_{E|S}||Q_{E|S})≥0; I_A<I_B iff Δ_A<Δ_B.
Let p,q,p_S,q_S true ratios rel independent direct-sum Gaussian base γ_S γ_E. Define actual conditional numerator N=p q_S−q p_S (extra conditional difference; ∫γ_E N=0 exactly). Taylor identity for r log(r/s)−r+s:
  f(r,s)=(r−s)^2∫_0^1 (1−t)/(s+t(r−s)) dt.
Substitute r=p/p_S, s=q/q_S:
  **Δ_C=∫_0^1 (1−t) E_γ[N²/B_t] dt,**
  B_t=q_S[(1−t) q p_S + t p q_S]≥c³.                         (2)
This formula is exact at any original fixed detector amplitude, unlike .5||N||² approximation valid near unit ratios. It is pointwise positive, so common-path direction never enters via subtracting two larger KL estimates.

Define product measure dλ=(1−t)dt dγ(y). For ANY real polynomial f(t,y) (or any square-integrable admissible test) algebra:
  N²/B = 2N f−B f² +(N−Bf)²/B.
Therefore
  **L_f := E_λ[2N f−B f²] ≤ Δ_C ≤ L_f+c^-3 R_f,**                  (3)
  R_f=E_λ[(N−B f)²].
Lower can also max with 0. Upper is a true residual upper for **nonlinear conditional KL**, not a variational lower alone. Both use only Gaussian expectations of polynomial f times products of likelihood ratios (never evaluating log p/q). For shared empty, also certifies full KL via B_t=(1−t)q+t p and N=p−q.

### Completeness (not merely a variational family)

f*=N/B_t; since E_λ N²<∞ and B≥c³, belongs to L² of B_t² dλ. This weighted measure has finite total mass and some Gaussian-square exponential moment in y using product bounds above; t∈[0,1]. Multivariate polynomials dense in L² of this measure. One precise proof: a function orthogonal to all polynomials yields a signed measure (density function × weighted measure) with entire multivariate Laplace transform by Cauchy against exponential tails, all Taylor coefficients zero; hence Fourier uniqueness gives zero measure. Therefore polynomials f_m can approximate f* in L²(B² dλ), i.e. R_f→0, and gap in (3)→0. Can choose f by linear least squares with basis monomials / orthogonal polynomials: Gram G_ij=E_λ[B² φ_i φ_j], h_i=E_λ[N B φ_i]; any approximate computed f is valid, exact optimizer not necessary for rigor. No require actual Markov observation. This gives a systematic finite-dimensional, globally valid moment certificate, unlike a nonconvergent unproved density series.

### Finite true-moment error budget, so logs/large-dimensional quadrature never required

Construct p_hat,q_hat,pS_hat,qS_hat from finite degree D of true moment Hermite series, approximation L^12 errors≤ε from (1) plus interval errors in coefficients. Let all true/approx norms in L^12 ≤M (may use M≥true bounds+ε). Compute polynomial N_hat and B_hat_t from exact products (approx ratios need not be positive). Hölder with triple products gives safe
  δ_N=||N−N_hat||_{L²(λ)}≤4 ε M,
  δ_B=||B−B_hat||_{L⁴(λ)}≤3 ε M².
(λ mass=.5, t interpolation convex; joint/shared product treated in same movie dimension.) For any f supplied as explicit polynomial:
  Lhat=E_λ(2 Nhat f−Bhat f²),
  Rhat=E_λ(Nhat−Bhat f)²,
  E_f=2 δ_N||f||_{2,λ}+δ_B||f||_{4,λ}².
Then |L_f−Lhat|≤E_f, sqrt R_f≤sqrt Rhat+δ_N+δ_B||f||_{4,λ}. Rigorous interval:
  **Δ_C∈[max(0,Lhat−E_f),
    Lhat+E_f+c^-3(sqrt Rhat+δ_N+δ_B||f||_{4,λ})²].**                 (4)
Every hat integral involves only polynomial Gaussian moments & exact ∫_0^1(1−t)t^kdt=1/[(k+1)(k+2)], hence deterministic arithmetic obviates high-dimensional log/quadrature. Rigorous arithmetic may use rational or outward intervals and feed measured/analytic true tensor intervals, with uncertainties of each coefficient retained. Since no logs of approximate likelihoods, negative truncated polynomials are harmless. D increasing reduces approximation error, f basis increasing decreases true residual; actual input tensor accuracy still matters, not hidden by algebra. Compute A upper and B lower of Δ directly, PASS ordering iff strict gap; do not replace full KL in exponent ratio or formal gate. Similarly exact Hellinger at finite R can use clipped/normalized density approximations: square-root norm is stable in L² given positive c, so finite-moment enclosures can certify Chernoff for symmetric reversal as well; critical scaling remains independent.

## Deterministic algebra unit test (synthetic Gaussian mixtures only; never physical data)

Archive toy_hierarchy.js and TOY_RESULTS.json. Two Gaussian-shift mixture p with equally weighted shifts ±(.35,.40), q flip extra coordinate, common shared one coordinate. Exact Gaussian expectation of any product of shift likelihoods times monomial:
  ∫γ Π l_{z_i}(y) y^α
      =exp[(||Σz_i||²−Σ||z_i||²)/2] E[(G+Σz_i)^α].
Hence polynomial least squares uses exact analytic moment formulas, only final floating arithmetic for toy. Independent direct 2D midpoint quadratures (step .06 and .03) both yield .031537134282539 nat. Hierarchy:
| y degree | t degree | terms | lower | upper |
|---:|---:|---:|---:|---:|
|2|1|12|.0285813393|.0374324682|
|4|2|45|.0312034054|.0322861720|
|6|2|84|.0314896333|.0316513313|
All encompass independent direct value. This is a deterministic test of algebra, not certified toy interval arithmetic, not an experiment/estimation of R3 or other physical family. Code exactly replayable via node toy_hierarchy.js. True TIRG tensor inputs still required and not claimed available at all R. Existing 512 R3 pilot trajectories had antithetic/conditional anchor design, not independent new stationary population moment data; do not silently treat them as such.

## 2. Genuine stability of original R3 ordering to small cadence shifts (same original model, no actual protocol revision)

A separate result from global likelihood control. Gaussian shift l_z(y)=exp(y·z−||z||²/2):
  ||∇_z l_z||_{2,γ}²=e^{||z||²}(m+||z||²), m=noisy movie dimension.
For any coupling of actual latent movies Z,Z' with exp moment bounds above, straight interpolation + Minkowski/Cauchy:
  ||L_Z−L_Z'||₂ ≤ K_L sqrt(E||Z−Z'||²),
  K_L=sqrt[2(m+1) max(M_2(Z), M_2(Z'))].
Both ratio lower c and ||L||₂≤M_{1/2}. Direct entropy difference using |log u−log v|≤|u−v|/c, log⁺u≤u:
  |D(L||M)−D(L'||M')|≤C_D (common bound on ||L−L'||₂, ||M−M'||₂),
  C_D=1+3(M_{1/2}+|log c|)+c^-1 M_{1/2}.
For actual reversal M/M' are frame permutations so same L² difference. These constants fixed finite R uniform across all cadence changes because stationarity controls movie moments.

For actual coupled stationary movie Z_C(h),Z_C(h') (same true path at respective times; no new simulation), δ=|h−h'| in physical units. Direct actual SDE Cauchy and Brownian second moment per projected mode:
  E||W_C(X_t−X_s)||²≤2|t−s|²||W_C||op² E||b||²
                           +4|t−s| tr(W_C W_C^T)/V.
Sum four changed time frames j=1..4:
  E||Z_C(h)−Z_C(h')||²≤60δ²||W_C||op² E||b||²+40δ tr(W_C W_C^T)/V.
Consequently **|I_C(h)−I_C(h')|≤K_C sqrt δ** for δ≤1, with explicit finite K_C from C_D K_L and the physical detector normalization, original b moment. This is not restricted to small detector amplitude.

Prior R3 same original steady movie mathematical/statistical conditions gave A upper .0000501668414559406 and B lower .0000507307003411988 (commit 94ecc4c3), gap g0=.000000563858885258152. The same conditional event now entails:
  **I_A(h)<I_B(h) whenever |h−h0|≤min(1,h0/2,[g0/(2(K_A+K_B))]^2),** 
gap at least g0/2. Original h0 physical .004 at R3; larger R conversion by κ² required as prior. Constants finite, so an open positive interval strictly exists. Crude aggregate exp-moment bound may give astronomically small certified interval; no assertion practical error tolerance, no new cadence experiment, no change frozen acceptance, no new independent R, and not promoting conditional R3 to unconditional population theorem. To get useful numerical radius plug tighter true directional exp norms/measurement calibration; do not use independent conjugate calibration to change same-original sensor.

**结论**：现在第二关有真正 finite-R global convergent absolute conditional KL moment residual scheme and conditional R3 strict-order continuity. 对实际临界族仍需真 ξ、真实五帧矩/误差、独立 z & asymptotic J²/Jp；本轮没有凭合成 toy 或一般定理宣称 Gate D PASS。0 new physical integrations, confirmation sealed.
