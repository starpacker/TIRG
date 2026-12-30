# 夜间并行轮 39：原 sharp-Galerkin 的平面界面偏置严格不被 cutoff 消掉；精确 Cole–Hopf field/readout mixing 审计

**Gate D OPEN。** 原 fixed-drive zero-field 3D stochastic model/protocol 未变；0 新物理积分或确认集访问。本轮转向第一关的直接物理风险：裸 zero-field 是否真是无偏路径？证明在原有限 Fourier Galerkin generator 的一类**明确 admissible 平面两壁状态**，被动/质量作用严格无扩张偏向，active fixed drive 却严格使正相扩张，任意有限 R 的符号不依赖 t→0 或 smooth-cutoff 代替。另给出 exact nonlinear field transformation，解释 bare observation mixing 与不可逆噪声/UV 残差不可能同时消除。真实 stochastic critical point 仍需证明；不能把 deterministic invasion sign 当作 stochastic critical no-go。

## 1. Primary physics audit: active Model A 中 neutrality 需要 field tuning

新核对 Ziethen, Chatzittofi, Cates & Nardini, [arXiv:2607.05194](https://arxiv.org/abs/2607.05194) (2026), §III, eqs.(32),(40)–(44), Fig.2 & perturbative eq.(51). 其 nonconserved AMA 的平面界面确定性 neutral locus 取决于 activity 与外场，弱扰动在该论文 dimensionless unit 中约 h_p=−4λ_p/15。他们研究的是 nucleation/弱噪声和 continuum phase front，不能直接用于 original finite noise、3D criticality、sharp spectral cutoff 的总体 proof。Caballero–Cates 2020 [arXiv:2002.02281](https://arxiv.org/abs/2002.02281) 的 critical RG 假定接近已调临界点，和 bare fixed zero external field 的认定不同。此处用这些文献校对符号与物理，下面原 Galerkin 测试是独立解析而非外部 quote。

原 physical deterministic drift (actual SDE generator drift):
  b(X)=P[9 ΔX + t X−X³/18 + a |DX|² + h], t=−τ>0, a=.18sqrt3>0.
Original h=0 fixed, cutoff |k/R|≤1. 外场 h here only symbolic conjugate source for direction derivative, no added field experiment. Dimensional relation to paper: m0=sqrt(18t), scale X=m0 φ_p, spatial x=sqrt(9/t) x_p, h_p=−h/(t m0), λ_p=−a m0/9. The paper's perturbative neutral line thus maps to h_*(a,t)≈−(8/15)a t² (sign convention positive h in drift favors +). This is a **deterministic interface bias scale**, not actual stochastic critical field.

For unprojected local PDE, increasing traveling front φ(x−ct) connecting ± stable reaction roots solves
  9φ''+a(φ')²+cφ'+tφ−φ³/18+h=0 .
Multiplication by e^(2aφ/9) φ' produces exact first integral:
  c∫e^(2aφ/9)(φ')² dx
     = −∫_{φ_-}^{φ_+} e^(2aφ/9)(tφ−φ³/18+h)dφ .
At h=0, φ±=±m0, weight favors positive part of odd integrand, so integral strict positive, c<0 (positive phase invades). Neutral weighted area has derivative wrt h=∫weight>0, unique zero in two-stable-roots range and negative h. Expand γ=2a m0/9, ℐ(h=0)=t m0² ∫_-1^1 e^{γ x}(x−x³) dx=t m0²[(4/15)γ+O(γ³)]; derivative wrt h near0≈2m0. Thus h_*=−(8/15)a t²+O(a³ t³), consistent citation. This alone assumes unprojected deterministic front and does not establish actual original stochastic h_c.

## 1. 更强：原 finite sharp-cutoff Galerkin generator 的正相扩张方向 exact sign

### A. Construct a permitted planar two-wall curve with nonnegative Fourier coefficients in the tangent

Set physical period B=2πR in x1, profiles independent of transverse x2,x3. Use smooth spectral taper χ(s) even, nonnegative, =1 on |s|≤.9, support |s|≤1. It is only for selecting test field, **not changing P or b**. Passive continuum tanh width L=sqrt(18/t), derivative
  g(x)=t sech²(x/L), ∫g=2m0,
  ghat(s)=m0 π L s / sinh(πL s/2)≥0 (continuous at 0).
Take g_χ inverse Fourier of χ ghat (Schwartz, real even, ∫=2m0). Periodize g_p(x)=∑_{n}g_χ(x+nB), Fourier coefficients ghat(k/R)χ(k/R)/B≥0 and zero outside original cutoff. Normalize K_p=g_p/(2m0) to ∫_0^B K=1 (K may have small signed sidelobes; positivity in Fourier suffices).

Let step profile σ_s(x) be +m0 on interval [-s, B/2+s] mod B and −m0 outside. Define admissible planar Fourier field
  Φ_s = K_p * σ_s   (periodic convolution with ordinary Lebesgue).
At s=0, Φ_0 half-period antisym: Φ_0(x+B/2)=−Φ_0(x). Tangents:
  ∂_x Φ_0 = g_p(x)−g_p(x−B/2) := v,
  ∂_s Φ_s|0 = g_p(x)+g_p(x−B/2) := w.
Thus w corresponds **increasing positive-domain length by moving both walls outward**; v is translation tangent. Both real original retained fields. In Fourier, v coefficients=2 g_p,k for odd k,0 even; w=2 g_p,k for even k,0 odd. All these coefficients real nonnegative. w zero coefficient w_0=4m0/B>0. For every R with a nonzero odd retained mode (true R≥1), v nonzero.

### B. Original full sharp P disappears *exactly in this directional pairing*

Because w in retained P, <w,P f>=<w,f>. Passive part 9ΔΦ_0+tΦ_0−Φ_0³/18 half-period antisymmetric, w symmetric; integral exactly zero at **every finite R**, no approximating passive stationary front:
  ∫_0^B w (9 Φ_0''+tΦ_0−Φ_0³/18) dx=0.
Active |DΦ_0|²=v². Fourier coefficients of v² are convolutions of nonnegative real v_k, hence nonnegative for every k; w also. Parseval gives exact
  ∫ w v² dx ≥ w_0 ∫ v² dx >0 .
Thus original drift projection, at h=0:
  **<w,b(Φ_0)> = a <w,v²> >0.**
No P artifact, true original finite deterministic drift and hence actual stochastic generator's instantaneous conditional drift at that explicit state. The scalar projected expansion speed ̇s_dir=<w,b>/||w||²>0. This is NOT proof trajectories stay on manifold Φ_s or that actual stochastic stationary measure concentrates there. It is a real physical direction in original mode space, unlike merely unprojected PDE analogy.

Symbolic field response <w,h>=4m0 h (using unnormalized planar integrals; physical volume normalization cancels ratios). Neutral directional field
  h_dir(R)=−a ∫ wv² /(4m0)<0
strict for every such R. Original zero field path cannot be described as unbiased between ± domains even at deterministic two-wall generator level. This does not by itself decide critical point may shift m or be fluctuation-renormalized.

### C. true numerical magnitude in original scaled units, controlled cutoff error, large boxes

For fixed t>0 and B→∞, opposite walls separate; g_χ Schwartz gives cross integrals vanish, ∫wv²→2∫g_χ³, ∫w²→2∫g_χ². Hence h_dir→−a∫g_χ³/(2m0); s_dir rate→a∫g_χ³/∫g_χ². This large box limit is purely deterministic, can take before τ variation. If t→0 as well require B/L≫1.

Continuum g has
  ∫ g²=(4/3)t² L,
  ∫ g³=(16/15)t³ L,
so ratio (4/5)t. Explicit taper error for t≤.234:
  ||g_χ−g||∞/t ≤
  2 L² exp(−.9 A) [ .9/A + 1/A² ] / [1−exp(−1.8 A)],
  A=π L/2, L≥sqrt(18/.234)=8.77058...
Derivation use Fourier tail, 1/sinh(A k)≤2e^(-Ak)/(1−e^(-1.8 A)), integrate k≥.9. The bound decreases with L≥8.77 (numerator prefactor affine L times exponential, denominator increasing), at minimal L <4.48×10^−5; conservative ε0=.00005. Projection taper ∥g_χ∥₂≤∥g∥₂; 
  |∫g_χ³−∫g³|≤3 ||g_χ−g||∞ ∥g∥₂² ≤3 ε0 t ∫g².
Hence exact deterministic **large-box** directional speed lower
  a ∫g_χ³/∫g_χ² ≥ a t (4/5−3 ε0) > .799 a t ,
and
  |h_dir(∞)+(8/15)a t²|≤2 ε0 a t².
For original deepest τ=−.234, t=.234,a=.18sqrt3, speed magnitude >.0582 physical length/time (expansion), |h_dir(∞)+.0091046567|<1.8×10^−6. This quantifies the sign and scale expected in **true original cutoff admissible deterministic wall states**, does not claim this is stochastic h_c or any of old R3/R5 independently calibrated fields. R3/R5 not necessarily separated-wall regime; finite sign proof still holds, not velocity limit.

**Criticality implications/caveat:** at original fixed bare h=0, deterministic phase neutrality cannot be taken for granted; stochastic relevant-field tuning must either compensate this precise sign by fluctuation/conditional feedback or the original path is not actually the presumed critical approach. Original local bath noise is fixed (n=N/V≈4.189), not globally vanishing as R grows; near-interface thermal renormalization may shift/cancel. The paper's weak-noise result & our deterministic sign therefore *do not* prove stochastic no critical point. They provide a concrete physical falsification target for the previously identified sharp-UV / conditional hidden force issue, stronger than generic codimension argument but not Gate1 PASS.

## 1/3. 原 actual stationary global inversion breaking is uniformly nonzero, distinct from IR emergent symmetry

For original actual invariant μ, define reflection R X=−X and odd observable
  F_odd=τ q+∫X³/18 .
Actual q stationarity gives Eμ F_odd = a E G. Archived actual strict EG>.344 uniform eventual, a>.31 ⇒ positive >.106. Reflection pushforward ν=R_*μ gives Eν F_odd=−a EG. ROUND28 true aggregate Q all fixed moments ⇒ Eμ F_odd²≤C uniformly (τ bounded). Hellinger Cauchy (same second moment under reflection) gives
  H_unnorm²(μ,ν) ≥ (2a EG)²/[4 Eμ F_odd²] ≥ c>0,
and D(μ||ν)≥H_unnorm² if finite. Thus **bare full-state inversion asymmetry cannot disappear uniformly R**, even with zero external field. This is global static φ inversion, not physical time reversal and not measured irreversible KL. IR critical *emergent* symmetry of suitably centered low field may still arise; full background remains. Important not to use source paper's fixed-point φ↔−φ identity as exact full finite-R stationary law.

## 2/3. 原 full sharp-cutoff stochastic equation 的精确 Cole–Hopf 型坐标与 bare observation mixing

Set c=a/9 and u=(exp(cX)−1)/c, real field pointwise one-to-one for retained X; u not generally bandlimited, image is nonlinear finite-dimensional manifold. Use actual original full SDE at each spatial point, quadratic variation d[X(x)]_t=(2N/V)dt=2n dt. Define f(X)=tX−X³/18+h and sharp residual
  E_P(X)=(P−I)[−X³/18+a|DX|²] .
Then exact Itô at each x:
  **du = 9 Δu dt + (1+c u)[ f(X)+c n+E_P(X)]dt
                           + sqrt(2/V)(1+c u) dW_P.**
Proof: u'=1+cu=e^(cX), u''=c(1+cu), and 9Δu=(1+cu)(9ΔX+a|DX|²). This is original model re-expressed, no unprojected approximation. New Ito source c n positive, noise multiplicative and finite-rank covariance
  2/V (1+cu(x))(1+cu(y)) P(x,y)dt .
Cutoff residual E_P remains. Thus nonlinear transformation can remove explicit local a|DX|² in deterministic term, but **does not restore detailed balance**: exact noise and projected manifold/UV terms must accompany it. Full path KL invariance under one-to-one even coordinate transform means actual EPR unchanged; do not confuse effective visually simple drift with reversible full path. In a formal unprojected continuum, Ito n depends on UV; here fixed physical cutoff makes n finite and exact.

For actual finite R, stationary polynomial confining tails imply exp(cX) integrable; spatially integrate stationary Ito:
  E∫(1+cu)[ f(X)+c n+E_P]=0 .
Mean residual coupling involves only (I−P)e^(cX) because E_P high; constant and cX parts orthogonal, nonlinear tail starts at order c² (formal small-c expansion). Positive Ito source alone doesn't prove actual effective h, because weighted f and E_P correlations can exactly cancel. No use of unproved uniform local exponential moment in full actual critical sequence.

Camera original reads Fourier coefficients of X, not u. Exact inverse
  X=(1/c) log(1+c u).
Pointwise small-field re-expansion X=u−(c/2)u²+... gives bare **energy/composite observation mixing** (X_k=u_k−(c/2)(u²)_k+...). It is a concrete physics origin for why an apparently simpler dynamical coordinate need not yield same observation algebra; (u²)_k includes hidden modes, cannot be implemented as an invertible transform of the three measured low modes alone. This is analogous in form to frozen Phase02 reversible mixing, but **bare c=a/9 is not the RG eigenoperator p nor its actual exponent**. One must retain noise/UV transform and dynamic mixing. Expansion is legitimate locally/bounded fields or clamped reference with controlled local moments; don't apply as uniform asymptotic original critical theorem without proper tail/operator RG.

For general fixed latent field law P,Q, mathematically moving observation coordinate by small λ quadratic observable (not actual protocol) has exact Hermite-moment derivative: for any product of measured scalar entries v_j,
  d/dλ Δ E∏_j[v_j+λ (u²)_{k_j,t_j}] at λ=0
    = ∑_j Δ E[(u²)_{k_j,t_j} ∏_{i≠j}v_i].
This is where hidden higher-degree tensors can enter fixed-camera time arrow after field mapping; no implication that actual A fourth order coefficient must equal only Jp. Spatial charge of quadratic field is still k, so triad/quartic measured charge rule persists. Noise transformed at full-state level but original detector separately measurement of X stays same. A's extra pair-power J² competition, fixed physical clock and exact original tensor bounds (ROUND34/35) still mandatory. No protocol change or alternate readout acceptance.

## Verdict

Original sharp-Galerkin explicit two-wall deterministic expansion bias **strict positive at zero field** even finite R, plus exact asymptotic compensating directional field ~−(8/15)a t², true stationary full inversion remains broken, and full-field nonlinear coordinate mixing exact. These are physical constraints explaining why original bare zero external field cannot be assumed tuned and why observation mixing cannot be removed by coordinate simplification. They do not prove original stochastic critical absence/existence nor any frozen-camera sign; actual fluctuation field compensation, ξ diverging, I_A/I_B and z/θ/Jp remain OPEN. Zero physical integrations.