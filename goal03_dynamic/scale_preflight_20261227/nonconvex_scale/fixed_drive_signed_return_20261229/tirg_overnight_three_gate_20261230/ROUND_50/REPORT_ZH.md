# 夜间并行轮 50：真实 A/B 共有—额外 detector 的双幅值选择定则；相对 Fisher 热流的条件单调性及噪声指数误判

**Gate D OPEN。** 0 新物理积分。本轮正面攻观察通道机制：将原始固定五帧的 shared 两模 history 与 extra 模 history 分开，证明真实有限 R 下的双幅值 leading order、conditional weak-extra 导数和强噪声 heat-flow elasticity。该定理明确区分 *同时削弱全部传感器* 与 *固定已有存量，只削弱新通道*；两种选择规则可完全不同。原 detector 仍完全冻结，所有幅值/热流只是数学比较，不启动 Phase04 或改物理采样。

## 2/3. Exact conditional detector heat flow and finite R strong-noise elasticity

原连续 steady latent movie forward/reverse laws P,Q，R46 已证在 finite R 有真实 quartic exponential tail，因此所有 Gaussian-convolved likelihood L^p 及梯度解析。Whiten 原固定 Gaussian covariance，每个历史噪声额外数学扩大为 variance t>0 （原 t=1）。Real density p_t=P*γ_t,q_t=Q*γ_t. Heat eq ∂_t p=.5Δp, ∂_t q=.5Δq, finite-R exact relative de Bruijn:
  **d I(t)/dt = −.5 J(t), J(t)=E_{p_t}||grad log(p_t/q_t)||².**    (1)
Proof differentiate and integrate by parts. For any fixed t compact inside (0,∞), true latent quartic exponential bound gives Gaussian upper tail for densities (split |Z|≥|y|/2), Jensen gives Gaussian lower. Gaussian posterior score grad log p=−(y−E[Z|y])/t has at most linear growth: posterior squared distance tail from exponential weighting and Jensen denominator, E[||Z−y||²|y]≤E_prior ||Z−y||²+2t. Analogous q and time derivatives, so cutoff/limit justified. J=0 iff p_t=q_t hence latent P=Q by nonvanishing Gaussian characteristic function. Strict decrease else. This does not assume OU dynamics, and t is mathematical noise variance, distinct from physical frame time.

Let whitened amplitude δ=t^(-1/2), ratios p_δ,q_δ relative standard Gaussian. Suppose at fixed R,h the first nonzero Hermite difference degree d, P_d(y) true leading difference. R46 analytic L^p and gradient extension (differentiate e^{z y·Z−z²||Z||²/2} in y; exp moments still finite):
  p_δ−q_δ=δ^d P_d+o_{L^p}(δ^d),
  grad(p_δ−q_δ)=δ^d grad P_d+o_{L^p}(δ^d).
Uniform Jensen lower bound near δ=0, all ratios→1 in L^p. Hence
  I(t)∼.5 δ^(2d)||P_d||²_γ,
  J_whitened(t)∼δ^(2d)||grad P_d||²=d δ^(2d)||P_d||² (Gaussian chaos derivative identity),
  J_physical=t^-1 J_whitened.
Thus **−d log I/d log(t)→d**, or −d log I/d log(noise std)→2d. This is a measurable mathematical noise-elasticity exponent at finite R, not a critical dynamic exponent. Actual regular weak-detector Hellinger²~I/4 and symmetric reversal Chernoff comparable follow same ratio expansion; independent replicate detection ∼1/I.

## 2. Direct exact conditional gain under extra-noise heat flow, keep existing shared data fixed

Write original common two-mode noisy history S, extra history E. Δ_C=I_C−I_S. Keep S detector exactly fixed, add independent variance t only to E. Chain KL and heat flow in E coordinates alone:
  **d Δ_C(t)/dt = −.5 E_{P_{S,E,t}}||grad_E log(p_{E|S,t}/q_{E|S,t})||² ≤0.**
Strict unless conditional laws equal already (Gaussian injectivity for a.e. S). No requirement shared movie itself reversible. By finite actual moments and Gaussian smoothing, Δ_C(t)→0 as t→∞; follows also exact conditional series below. Integrate:
  **Δ_C(t)=.5 ∫_t^∞ E_P||grad_E log(p_{E|S,u}/q_{E|S,u})||² du.**
A/B with actual matched shared detector and extra noise scaling (R34 K45 common) gives exact signed heat-flow loss integral for their difference. Original R3 conditional gap g0=.563858885 μnat at t=1 (94ecc4c3, retain all premises) implies integral B−A≥g0, not pointwise heat-flow sign or critical exponent. This is consistent with prior observation-removal flow, not independent stronger KL lower.

### Increasing all noise together does NOT force conditional extra gain to decrease

For simultaneous shared and extra heat flow, write ell=log(p/q)=ell_S+ell_c, ell_c conditional. Then full minus shared relative Fisher is exactly
  J_SE−J_S=E_P||grad_E ell_c||²+E_P||grad_S ell_c||²
          +2 E_P <grad_S ell_S, grad_S ell_c>.
Last cross term has no generic sign (E_{p(E|S)} grad log q(E|S) need not vanish under p), so Δ may increase even though full I decreases. Concrete algebra toy: zero-mean Gaussian S with covariance [[1,.5],[.5,1]], reverse flips second coordinate; E=S+independent Gaussian variance .3 I, same conditional observation rule under both. At t=0 full S known, Δ=0 exactly. Add t independent Gaussian noise to BOTH S and E. Exact 2×2 eigenblock covariance KL (no simulation):
| t | full I | shared I | extra Δ |
|---:|---:|---:|---:|
| 0 | .666667 | .666667 | 0 |
| .1 | .545613 | .520833 | .024780 |
| .3 | .420168 | .347222 | .072946 |
| 1 | .227282 | .133333 | .093949 |
| 3 | .078589 | .031746 | .046843 |
| 10 | .013645 | .004141 | .009505 |
Both complete KL and shared decrease, while extra gains increase then decrease. This is a mathematical counterexample; toy not original physical model. It prevents interpreting simultaneous detector attenuation as monotone conditional recovery; changing relative sensor strengths must be carefully normalized.

## 2/3. Exact leading conditional moment for weak extra with ANY fixed shared exposure

Define two independent mathematical amplitudes η for shared S latent Z_S, ε for extra latent U_E, both with fixed unit Gaussian noise after original whitening:
  p_{η,ε}(s,e)=E_P[l_{η Z_S}(s) l_{ε U_E}(e)], q reverse.
  p_S(η),q_S(η); N(η,ε)=p_{η,ε} q_S−q_{η,ε} p_S.
R46 actual finite-R exp moments imply entire L^p in (η,ε), including all joint/shared products. Fix η>0, not necessarily weak. Conditional latent moment differences
  ΔM_n(s)=E_P[U_E^{⊗n}|S_η=s]−E_Q[U_E^{⊗n}|S_η=s].
True conditional likelihood scores in E may not have zero mean given S, so do not use conditional Jensen mean0. Instead joint ratios mean0 globally and uniform positive lower c for |ε|≤1, exact R46 conditional denominator B_t≥c³, N coefficients:
  N_n(s,e)=p_S(s) q_S(s) <ΔM_n(s), H_n(e)>/n!, n≥1.
Any finite-R posterior moments needed here integrable under P_S because numerator L^p products, p_S,q_S≥c, finite moments; actual forward/reverse shared densities not equated. If d_e is first n with nonzero ΔM_n on positive P_S measure, then N=ε^{d_e} N_{d_e}+o_{L^p}(ε^{d_e}). B_t→p_S q_S² pointwise and with sufficient L^p control. R46 exact positive representation yields
  **Δ_C(η,ε) ∼ (ε^(2d_e)/2) E_{P_S} ||ΔM_{d_e}(S)||²/d_e! .**        (2)
Here tensor Frobenius norm symmetric, Gaussian Hermite orthogonality uses full ordered tensor /d_e!. Gradient in E similarly chaos d_e, so noise std elasticity −d logΔ/d logσ_E→2d_e. If every ΔM_n=0 a.e. then analytic N≡0 in ε (conditional latent equality; exact all noise invisibility).

Crucial: d_e is degree in **extra** field conditional on the entire *already measured* shared history, not total degree. E.g. d_e=1 iff conditional extra mean different in forward/reverse. A quartic total-movie arrow can already have one extra factor times three shared factors. Once S at fixed sensitivity is given, that displays ε² dependence, not ε⁸. Translation neutrality only constrains joint charges; after conditioning on S the phase reference is supplied. Therefore simultaneous d_A≥4/d_B≥3 does NOT imply extra-only sensor exponents 8 vs6.

### Actual charge proof for simultaneous weak shared and extra amplitudes

Use original a,b generating independent spatial translation characters; orientation choices can flip signs without changing integer degree. c_A equivalent to a+2b, c_B to a+b. For neutral signed counts (i,j,k) in (a,b,c), conditions i=−k,j=−m k with m=2 (A) or 1 (B). For shared total Hermite degree r and extra total s:
  r≥(1+m)|k|, r−(1+m)|k| even,
  s≥|k|, s−|k| even.
Same neutrality for each coefficient of actual joint likelihood. In conditional numerator N, coefficients are products of neutral joint and neutral shared ratios, so charge eligibility preserved. s=0 cancels **exactly** (N marginalized over E zero). k=0 demands r,s even; degree (0,2) time-even identically for same single complex mode by stationarity and spatial inversion (covariance real & symmetric under time reversal). All true total-degree≤2 time-odd terms vanish. Therefore lowest possible extra-containing bidegrees:
| camera | phase-sensitive | pair-balanced |
|---|---|---|
|B| (r,s)=(2,1) cubic | (2,2),(0,4), higher |
|A| (3,1) quartic | (2,2),(0,4), higher |
No actual nonzero coefficient asserted solely from eligibility (especially A pure J² pair-power can remain).

For simultaneous weak amplitudes η=δ^α, ε=δ^β with α,β>0, analytic bivariate series N=Σ η^r ε^s N_{rs}. Define w_C=min nonzero weighted degree αr+βs, accounting for sums of polynomials at tied degrees; if all leading tied terms cancel, take next nonzero. Actual finite list is sufficient at any target order by bivariate Cauchy, since α,β>0. Then p,q,p_S,q_S→1 in L^p, R46 denominator positive:
  **Δ_C(δ) ∼ .5 δ^(2 w_C) ||Σ_{αr+βs=w_C} N_{rs}||²_γ**
if leading sum nonzero. 
Charge lower weights:
  w_A ≥ min(3α+β, 2α+2β, 4β);
  w_B ≥ min(2α+β,4β).
If actual B cubic (2,1) nonzero and **0<α<1.5 β**, then its unique smallest eligible weighted degree =2α+β, and each of A lower weights strictly greater. Therefore
  **Δ_A=o(Δ_B) and I_A<I_B for sufficiently small δ**, in this open anisotropic detector-scaling cone at fixed physical system and lag with true B cubic. This is independent of actual higher-order coefficients. At α≥1.5β, extra-only pair-power degree4 can compete, and strict selection is not implied. Even in cone, full KL ratio may be dominated by shared signal (minimum shared degree4α), e.g. α<β/2; strict extras ordering does not then imply full detection cost ratio separation. Original raw detector uses comparable noise scaling, not a freely tunable α/β; no protocol change or extrapolating finite R result to actual ξ.

### When is the true cubic (2,1) nonzero?

ROUND10 true actual original B three-frame rectangle ∆_R(h) has lim_{h↓0}∆_R(h)/h²=2sqrt2 a S_c/(V R²)>0 (physical lag, finite R). It is a cubic contrast with exactly one B-extra and two shared factors; independent centered Gaussian readout doesn't change this latent moment. ROUND17 proved actual finite-R positive-time real analyticity (sectorial diffusion form, actual stationary weight), hence true B cubic nonzero at generic h except isolated zeros. Accordingly the anisotropic selection theorem holds for actual fixed-drive B at each finite R and sufficiently small h, and generically in h. At original frozen .004, earlier R3 conditional full KL positivity/order known but not a verified *pure cubic* tensor coefficient in available data; do not equate one prior c-leg contrast or sign-discrimination bound with pure cubic without source verification. The generic-lag theorem does not show frozen .004 misses all zeros across the unknown critical family. No choosing h from observed success.

If B cubic nonzero, fixed η shared conditional mean coefficient for weak ε is generically nonzero in η as well: N_{*,1}(η) analytic L², η² coefficient is the nonzero B cube, since lower total-degree time odds vanish. Choose scalar Hermite pairing with this coefficient; analytic scalar not identically zero ⇒ isolated possible positive η zeros. Thus d_e=1 for generic positive η at such R,h. Not automatically at original η=1. Analogous A if its actual (3,1) quartic coefficient nonzero; may also d_e=1 once shared given. In simultaneous isotropic weak detector regime α=β, actual generic B d=3, A d≥4; full I_B~const δ^6 and I_A=O(δ^8) (shared degree≥4), independent replicate detection cost for A at least δ^-2 times B asymptotically (or infinite if A exactly invisible). This is a detector elasticity phenomenon at fixed finite system, NOT the sought physical θ difference at fixed frozen detector and true ξ divergence.

## 2. Actual original R3 order stable to small detector scaling

ROUND46 L² Gaussian likelihood stability for coupled latent Z,Z' gives |I_C−I_C'|≤K sqrt E||Z−Z'||² with explicit finite-R exp-moment constants. If mathematically scale only extra raw amplitude ε near original 1 (or all movie amplitudes together), same original latent trajectory coupling Z'−Z=(ε−1) Z_extra. Thus |I_C(ε)−I_C(1)|≤K_C' |ε−1| on ε∈[.5,1.5]. Original conditional R3 gap g0 implies **same-condition strict I_A<I_B on |ε−1|≤min(.5,g0/[2(K_A'+K_B')])**, gap ≥g0/2. Pure mathematical neighborhood, worst-case certified radius can be tiny; no altered actual sensor/noise. Combined ROUND46 cadence continuity rules out literal isolated exact equality immediately adjacent to original ordered point, not asymptotic evidence.

## Replay and status

noise_toy_and_charges.js and RESULTS.json contain deterministic synthetic Gaussian formula and exact integer charge enumeration through degree6. Only toy arithmetic (float covariance numbers); no actual new movie sample, no new physical acquisition or revised acceptance.

**结论**：厘清 two-amplitude observable selection, conditional mean leading degree, exact detector heat-flow monotonicity boundary and generic B selection cone. Actual same-family original .004 coefficient sign/rate, true zero-field critical family, independent z, J² vs Jp/singular EPR remain open; finite R mathematical detector limits are not Gate D. Zero integration, confirmed no new data access.
