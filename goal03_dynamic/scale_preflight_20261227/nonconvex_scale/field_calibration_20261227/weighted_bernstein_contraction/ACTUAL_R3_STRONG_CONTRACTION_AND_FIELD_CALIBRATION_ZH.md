# 更强精确 SOS：真实 R3 的 ordinary 共轭场 susceptibility 严格正，mean calibration 唯一
承接 ACTUAL_R3_GLOBAL_CONTRACTION_ZH.md。Same actual independent conjugate-field R3 continuous model, actual u=1,g=.02,r=1.4523611275675177>0, H as physical parameter. No physical trajectories; old data are not used to prove these statements. Finite R only.

## 1. 更强 exact rational univariate bound
第二批 deterministic Gram search 在 C=38 得 exact positive Gram；C=37,36 未在所用有限 iteration 找到证书（不是数学反证）。WEIGHTED_BERNSTEIN_DR38_CERTIFICATE.json：49 rational LDL pivots (>0), 784 exact real monomial groups, 独立 verifier 复核。严格
 ||w x′||²≤38||w x||²  (real degree≤3).
actual 3D slices ⇒ ||w∇x||²≤1026||wx||², θ=2g²·1026/u=.8208. Young 以 ε∈(θ,1) 分配 quartic dissipation：
 〈w,Db(x)w〉≤−r||w||²−κ||∇w||²−γ u∫x²w²,
 κ=1−θ/ε, γ=(1−ε)/2.
如 ε=.9, κ=.088, γ=.05。For mean proof choose ε=.84=21/25, κ=4/175, γ=2/25. Exact global contraction rate r unaffected. R3 actual binary parameters preserve strict margin.

## 2. Ordinary physical mean-H derivative, not only Dirichlet Gram
The mean-H denominator in actual calibration cannot be inferred from energy Gram, nor local PDE comparison principle because sharp Galerkin projection. New route uses true **stationary synchronous coupling**. For H1,H2=H1+δ (δ>0), unique actual stationary X1,X2 under common Brownian (pullback limit from global contraction; or stationary coupling via tightness), define w=X2−X1, midpoint x=(X1+X2)/2. Exact difference polynomial yields
 δ m ≥ r A+κ B+γu C+(u/24)D,
 where m=Ew_0, A=E||w||²,B=E||∇w||²,C=E∫x²w²,D=E∫w⁴.
(This has the extra nonnegative finite-difference cubic dissipation, not just Jacobian.) Thus m>0 for δ>0; if A=0 a.s., stationarity drift difference δe0 violates equality. Cauchy also m/δ≤1/r, E||w||²≤δ²/r² (and pathwise ≤δ²/r² by actual contraction coupling).

Zero mode actual stationary drift relation, subtract the two equations, all nonlinear and active terms retained:
 δ = r m+(u/2) E∫x²w+(u/24)E∫w³−2g E∫∇x·∇w.
Cauchy against the four true dissipations above gives
 **δ²≤δ m {r+u E||x||²/(4γ)+(u/24)A+4g² E||∇x||²/κ}.**
This is exact direct ordinary response bound; does not require score variance or approximate linear response. Under small H variation, actual moments continuous (true contraction + uniform moment bounds). Previous verified radial kinetic bounds near this R3 physical point give limsup midpoint E||x||²≤28.057, E||∇x||²≤166.429. Then ε=.84 gives
 **0.0099225 < m_H = dEρ X0/dH ≤ 0.688534** (display rounded outward).
Constants from actual bound, not nominal simulation SE. Differentiability independently follows from previous true analytic density response; alternatively pathwise stationary sensitivity ∂_H X_t=∫_{−∞}^t Φ(t,s)e0 ds with flow Jacobian norm≤e^(−r(t−s)), giving ||∂_H X||≤1/r. This pays actual local mean-field calibration denominator at R3.

## 3. Calibrated H(r) existence/uniqueness and mass direction
For fixed positive r in contraction range, constant deterministic equilibrium c_H solves r c_H+u c_H³/6=H (constant field has active=0, no projection issue). True stationary L||X−c_H e0||²≤−2r||X−c_H e0||²+2N. Hence E distance²≤N/r, |m(H)−c_H|≤sqrt(N/r). Since c_H→±∞, m(H) continuous strictly increasing and tends ±∞: there is **unique physical H giving mean0** at this R3 (within contraction regime, not necessarily within a particular finite H calibration search interval). Actual implicit H(r) derivative exists locally because m_H>0, using prior analytic physical score.

For r2=r1+δ>r1>0 and fixed H, the same stationary coupling gives δ(E Z_1−E Z_2)≥(2r1+δ)E||X2−X1||², Z_i=||X_i||². Thus total equilibrium/active stationary radial intensity strictly decreases along physical mass direction at fixed field. This is actual thermal response, not the correlation length ξ ratio. Ordinary mean mass sensitivity |m_r|≤sqrt(E Z)/r via stationary pullback H¹ coupling derivative. In particular actual local H compensation is finite, no Ward denominator assumption. True ξ calibration and nonzero-k compensated Wilson p remain distinct; not established by these uniform-mode monotonicities.

## 4. Scope
This strengthens fixed R3 true stationary convergence and physical calibration. It does not imply R4–6 global monotonicity (actual r may be negative and degree bound different), original discrete numerical integrator stationarity, actual h=.004 noisy movie KL, or critical Jp exponent. No new physical samples, no changed gate, R3 limited pilot still requires explicit authorization.
