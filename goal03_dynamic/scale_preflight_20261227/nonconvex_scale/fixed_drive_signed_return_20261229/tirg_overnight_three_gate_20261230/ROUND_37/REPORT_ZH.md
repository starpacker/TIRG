# 夜间并行轮 37：真实 high reference 的指数精度解码与实际条件熵分支；全高态长序列 KL 率严格快消失

**Gate D OPEN。** 原 full fixed-drive 3D zero-field model、原 A/B detector/cadence、确认集均未改；0 新物理积分。ROUND36 的真实 clamped 单软参数 decoder 获得 uniform exponential error bound，因而真正可以用于 original conditional-law mismatch 的 entropy-cost theorem，而非只 Fisher/MSE。与此同时以实际 high metric coupling 证明**全高态 skeleton 的任意长序列相对熵率**指数小，不再只限五帧高读出或固定维数。

## 1. 把 ROUND36 真 reference 校准统计变成 dimension-independent Lipschitz decoder

沿 ROUND36 原 high annulus H(.35≤|p/R|≤.75) prescribed complement ell=m+δe，真实 active clamped stationary ν_δ，bounded m, |δ|≤δ0, e real normalized constant/one Fourier soft mode κ_e≤κ_*. 原 reference actual monotonic calibration statistic
  T_e(y)=L_H^m F_e(y), F_e=∫ e X0³/18, X0=m+y.
Its expectation μ_T has μ_T'(δ)≥c>0 uniformly R,e; Var≤C/V。现在 need exponential tail on measurement error for weak soft amplitude sqrtS. Since T_e contains high-degree polynomial, not globally Lipschitz; do not treat it as Gaussian even though actual clamped noise-input map is Lipschitz.

### A. 根本不动原动力学，仅对数学证明 statistic 光滑裁剪

取 C_M smooth saturation equal identity on |x|≤M, |C_M|≤2M, derivative uniformly bounded, smooth transitions with derivative difference confined to tails; M large but **fixed** independent R,e. Build
  w_M=(1/6) P_H[e C_M(X0)²],
  b_M=−(9K+τ)P_H C_M(y)
         −P_H C_M(X0)³/18
         +a P_H ∑_j C_M(D_j y)²,
  T_M= <b_M,w_M> +(1/V)Δ_H F_e.
Last term constant in y (ROUND36). Original b,w remain used in actual drift/stationary reference. T_M is only validation observable, not physical simulation. K,D bounded on original physical band, all P_H L² contractions; clip pointwise map Lipschitz, all clipped output spatial L² norms bounded by fixed powers M. Hence
  **|T_M(y)−T_M(y')| ≤ L_M||y−y'||₂**
with L_M finite independent volume, κ_e and |δ|≤δ0. Important use K P_H C_M not unprojected derivative of clipped function, no new sharp Lp assumption.

### B. clipping can be made uniformly harmless for true mean calibration derivative

ROUND36 actual single-phase clamped family has uniform local moments of all fixed orders for X,D X and projected polynomial fields. Need additionally prove projected clipped polynomial *difference* tends0 uniformly to use derivative of mean, not just unprojected tails. Precisely:
- unprojected difference g_M(X,DX)−g(X,DX) and all first local derivative coefficient differences vanish in every fixed spatial-probability Lp uniformly as M→∞ by true local tails. This holds e,De bounded.
- centered P_H of each difference: Gaussian-input derivative factors M_{g_M'−g'}Y or DY with op≤C/sqrtV; multiplication Schatten + spatial Gaussian Poincare (ROUND24/36) gives centered projected difference Lp→0. No sphere Lp projection norm assumed.
- deterministic mean of difference in single-wave case is a function of phase k·x. For phase-shift covariant e_θ,ell_θ, θ derivative of expectation products involves ∂θ X, D∂θ X (true high tangent L² moments) multiplied by local derivative coefficient tails. Pointwise Cauchy then spatial L² integration gives derivative of mean difference→0 uniformly; terms with e'_θ multiply already-small local tails. P_H L² contraction, 1D phase H¹→L∞ ⇒ deterministic mean difference also→0 in Lp. For constant e, homogeneous high means vanish. Thus **projected clipped output differences** b_M−b_0,w_M−w_e→0 in every fixed spatial-probability Lp of genuine νδ.

Differentiate T_M and T_e in y via exact chain (including clip derivatives). All terms are products of projected b/w, local coefficient fields and true P_H,K,D bounded L² ops or their adjoints. Difference estimates use same coefficient tail smallness, projected field differences and uniform high local moments; e.g. X0²w_e−C_M(X0)² C_M'(X0)w_M split coefficient difference times actual w plus bounded moments times w diff. D adjoint ≤1 on original band. Therefore
  sup_{R,|δ|≤δ0,e} Eνδ ||∇_y(T_M−T_e)||₂² →0
as M→∞. True stationary parameter derivative v_δ has E||v_δ||₂²≤C (ROUND36). Differentiate reference expectations by pullback:
  |d/dδ Eνδ(T_M−T_e)| ≤ [E||∇diff||² E||v_δ||²]^.5=o_M(1).
Choose M once sufficiently large, independent R and δ; **μ_M'(δ)=d Eνδ T_M/dδ≥c/2** over original small interval, also ≤C_M. This is the genuine quantitative calibration retained after Lipschitz clipping; mean intercept may change, use actual μ_M curve (no assumption T_M mean0).

### C. true Gaussian-input concentration and exponential decoder accuracy

High clamped pullback same-noise common metric yields Gaussian Cameron-Martin endpoint Lipschitz≤C/sqrt V (original high νδ, non-Gaussian field). Composition T_M globally Lipschitz gives
  Pνδ(|T_M−μ_M(δ)|>u) ≤ 2 exp(−c_M V u²).
With one high state snapshot, estimator \hatδ=μ_M^-1(clamp T_M to μ_M range) monotone lower slope c/2 therefore
  **Pνδ(|hatδ−δ|>r) ≤ 2 exp(−c V r²)**,
uniform for δ in fixed interval, all sufficiently large R and κ_e≤κ_*. Also valid readout T_M with independent Gaussian noise variance c0/V (adjust constant), mathematical high benchmark only. This is sharper than ROUND36 MSE C/V, and provides non-asymptotic likelihood separation. No longitudinal physical simulation or calibration data run; the mean curve exists and derivative sign strictly proved.

## 1/3. Actual high conditional reference mismatch entropy: if reference is close below χ, true soft label must be reconstructed

Consider original actual stationary soft single coordinate δ=ψ_e (for constant q use δ=q−m, m actual mean with bounded center), high state H actual same annulus. True regular candidate S=Var δ, χ=VS→∞, standardized δ fixed p moments. Outside fixed |δ|≤δ0 mass superpoly relative S; restrict to this actual positive-probability event if necessary (conditioning tends1, same moments). Let P be the original **joint actual conditional-on-this-event** law of (δ,H), and Q=P_δ ν_{m+δe} be actual label marginal times prescribed single-mode high reference. Important both laws share exact label marginal. Q freezes all other complement coordinates differently from actual P; it is an analytical comparator, not asserting that H|δ equals this ν when other-low modes exist. Define actual discrepancy
  D_label = D(P||Q)=E_{P_δ} D(P(H|δ)||ν_{m+δe}).
This is a distinct reference relative entropy from ROUND26 barD (there conditioned on entire low cube), no interchange.

For the calibrated same one-snapshot estimator \hatδ(H), Q failure event E_r={|\hatδ−δ|>r sqrt S} has Q(E_r)≤2 exp(−c r²χ) for any fixed r>0. Binary data processing:
  D_label≥P(E_r) log(1/Q(E_r))−log2
         ≥ c r²χ P(E_r)−C .
Therefore **if actual D_label=o(χ), this actual (not reference-only) high snapshot estimates δ/sqrt S to vanishing error in probability** for every fixed r. Clip estimated normalized amplitude to [-M0,M0], use true candidate E|δ/sqrt S|^p bounded and let M0 grow after R→∞; gives
  E_P Var(δ|H)/S→0
for optimal actual prediction. Conversely if actual high-only residual variance ≥c0 S, then with fixed M0 large and clipped normalized estimator there exists a fixed error threshold r and actual positive failure probability p0 (otherwise normalized L² error→0 by boundedness and label tail), forcing
  **D_label ≥ c(c0) χ** eventual. Proof for restricted event transfers to unconditional P assuming uniform true moments; no physical sampling.

This is an explicit reference-to-actual decoder entropy lower/transfer, **independent of sign of actual clamped restoring reaction**. It makes precise ROUND35 H reconstruction vs orthogonal EPR dichotomy:
- if actual reference mismatch subcritical oχ, actual annulus near-perfectly recovers soft label and therefore shares physical slow prediction clock (ROUND35).
- if actual annulus fails to recover a fixed fraction, D_label≥cχ and true soft-labeled rank-CDF projected EPR J_CDF≥c κ²χ by actual residual variance and candidate moments (ROUND35).
Third possibility high reconstructs *and* large D_label (other-low effects), so no if-and-only-if. We have not proved actual D_label upper (may be extensive); whole actual low background signed current/criticality still OPEN. But “high clamped law ordinary, so high conditional state cannot encode critical δ” is rigorously false; any strategy trying to exclude actual criticality must distinguish mean-dependent reconstruction from fresh high fluctuations.

## 2/3. Actual strongly contracting high reference: full high-state skeleton KL step bound, all history lengths

ROUND36 static label decoder and five-frame fast arrow bound used finite-dimensional detector quantization. Here strengthen to **complete high-state transition law and arbitrarily long stationary sequences**, no assumption dimension fixed. Original reference fixed ell=m+δe bounded, actual high drift common metric M with .76 I≤M≤I and κ_H≥.5795. Let invariant ν and transition K_t(x,·), keep true active irreversible high reference (not OU). All inequalities uniform ell in single-wave class; can also use broader fixed ell with controlled moment constants.

### A. Couple by change of measure with deterministic energy budget

For x,y in high state, drive same high noise until t−1 (physical t≥1), metric distance shrinks to ≤e^(−κ(t−1))||x−y||_M. Over last unit add adapted control to y diffusion pointing toward x:
  u_s = c_t (X_s−Y_s)/||X_s−Y_s||_M   until meeting, 0 after,
  c_t=e^(−κ(t−1))||x−y||_M.
Metric distance derivative ≤−κ distance−c_t, hence meet by t; after coupling identical. Euclidean control norm≤c_t/sqrt(.76), deterministic energy integral O(e^(−2κ(t−1))||x−y||²). Same Brownian with covariance 2/V. Girsanov removes control with RN martingale and deterministic finite energy; both direction Rényi moments of RN (any fixed p>1) bounded exp(C_p V e^(−2κ(t−1))||x−y||²). At meeting actual terminal law under original measure is K_t(x), under change measure K_t(y). Conditional Jensen/data processing yields
  ∫ k_t(x,z)^p k_t(y,z)^(1−p) dz
       ≤ exp[C_p V e^(−2κ(t−1))||x−y||²] .
And swap x,y. Uniform finite R, no nondegenerate small-time regularity beyond actual elliptic controlled coupling. At the hit define control0; standard stopped construction with deterministic energy avoids Novikov issue.

Let Π=ν⊗ν, r(x,z)=k_t(x,z)/ν(z) (positive density), so forward stationary pair P_step relative Π r, true reversed pair Q_step relative Π r^T. ν(z)=∫ν(dy)k_t(y,z). For r^p, convex u^{1−p} in denominator; for r^−p, convex ν^{p+1} numerator:
  E_Π r^p ≤ E_{x,y~ν} exp(C_p ε_t||x−y||²),
  E_Π r^−p ≤ E_{x,y~ν} exp(C'_p ε_t||x−y||²),
where ε_t=V e^(−2κ(t−1)). True clamped reference exp aggregate tail (ROUND29) implies uniform exponential moment of ||x||² (even stronger tails); thus for ε_t sufficiently small:
  E_Π r^p, E_Π r^−p ≤1+C_p ε_t.
Likewise r^T (Π reversal invariant), E r=E r^T=1. Notice no assumption of product independence of actual trajectory; Π is comparison measure.

### B. Full forward/reversal pair KL O(ε_t), not sqrt(ε_t)

D≤χ²div, write
  I_step = D(P_step||Q_step)
    ≤ E_Π (r−r^T)²/r^T
    = E(r−r^T)² + E[(r−r^T)²((r^T)^−1−1)].
First term ≤C(E r²−1)=O(ε_t). For second by Cauchy:
  E|r−1|⁴ ≤ E r⁴−1 =O(ε_t)
  (polynomial identity r⁴−1−4(r−1)≥(r−1)⁴ for r≥0);
  E[(r^T)^−1−1]² ≤ E (r^T)^−2−1=O(ε_t) via Jensen E r^−1≥1.
Hence product bound O(ε_t), stronger than direct Cauchy with inverse moment O1. Thus
  **I_step ≤ C V e^(−2κ_H(t−1))**.
This is original high reference *complete state pair path KL*, no fixed detector dimension restriction. For stationary Markov skeleton of n frames, exact chain rule I_full,n=(n−1) I_step. All detector observations (any measurable fixed kernel with matched reversal, including T_M high decoder + Gaussian readout in §1) obey DPI, so for h_R=.004 R²,
  I_{obs,n}/(n−1) ≤ C V exp(−2κ_H(h_R−1)),
  **physical sparse entropy rate ≤ C V e^(−2κ_H(h_R−1))/h_R** for every n and limsup infinite n.
At frozen δ mixture (shared prior, label held constant whole movie), joint convexity gives identical upper bound independent n even if mixture itself non-Markov or posterior retains label forever. This is genuine long-record theorem for clamped high reference, not an iterated weak-detector/finite-frame expansion. No Gaussian state assumption, no physical run, no changing original camera.

Interpretation: on the same mathematically clamped reference, static high-state sensor can decode δ at microscopic precision, actual full high EPR continuous time may be extensive, yet **even full high state sparse skeleton rate** has a strict exponential upper at original slow cadence. This decisively separates static information / instantaneous entropy production / long-record detection in a nontrivial interacting subsystem. Actual original full fixed-drive low dynamics does not have proved uniform contraction; cannot transfer this rate bound to original A/B. If someone assumed entire original state obeys this contractive bound, they would rule out rather than prove polynomial weak arrow, so actual critical full/observed operator mixing still the central unresolved proof.

## Verdict

Exponential high decoder yields a **true actual conditional reference relative-entropy threshold** Ωχ whenever original high state fails to recover soft coordinate, independent of conditional restoring sign. Full high reference sparse KL rate bound obtained for unbounded-dimensional actual interacting state. Still no original population D_label upper or true fixed-drive critical family, same-family original IA<IB, independent physical z, J²/Jp and singular EPR subtraction. Gate D OPEN; 0 new physical integration.