# 夜间并行轮 34：原固定驱动的条件 rank-CDF 软流证书；finite Hermite KL 认证与冻结斜率的探测器维数审计

**Gate D OPEN。** 原 3D fixed-drive zero-field model、原 cameras、原冻结数据均未改动；0 新物理积分。此次实际严格增强 high-only-orthogonal EPR lower，从旧依赖 conditional residual variance 的 κ²/χ 提升到与 χ 无关的 κ²，并扩展为相对于全部其他坐标的正投影。第二三关给出可直接形成有限阶 moment certificate 的实际 KL 渐近式，明确 frozen near-four-dimensional ratio 在三维固定 raw noise 下可能有 detector attenuation 的混淆因素。

## 1/3. 原 soft curl 证书加强：conditional rank CDF 自动适应真实 hidden encoding

沿 immutable [47f64f7](https://github.com/starpacker/TIRG/commit/47f64f7) 的原 fixed-drive soft-labeled curl。e 为 normalized real first soft cosine, κ=1/R；T=P_A[K,M_e]P_A skew 在固定 physical annulus A (1/4≤|k/R|≤3/4)。原真实 high-curl contractions：
  ||T||op²≤9κ², λ_e=||T||HS²>.0043 Vκ²,
  E<j_A,T(∇_A φ+φ s_A)>=a λ_e E[φ ψ_e].
这里 j=b−s/V，真实 EPR Σ=V E||j||²，φ 任意足够弱可微 bounded complete-state scalar，正误由原 actual density IBP；a²=.0972 固定，非 perturbative。原 true stationary score bound E||s_A||²≤28.02 V²、E s_e²≤25V（ROUND12/原 directional）；可用更严 soft cap 但下述保守余量已有旧证据。没有改物理模型。

令 X_e=ψ_e (实标量)。选择 ℋ 任意包含 annulus A coordinates 的 complete instantaneous state subset，**排除 X_e**；特别可取 ℋ=全部其他 real retained coordinates，即 e^⊥，全包含 other-low and high fields，不只是 high annulus（此是更强 orthogonality）。在原真 joint stationary law 定义 conditional rank transform
  F_h(t)=P(X_e≤t | ℋ=h),   φ=2F_ℋ(X_e)−1.
有限 R actual elliptic joint density 正，conditional density continuous nondegenerate。Probability integral transform ⇒ |φ|≤1，**E[φ|ℋ]=0 exactly**。它不是人为测量通道，而是一个 conditional-state-dependent proof witness。与旧 tanh((ψ_e−mean)/sqrt S) 的区别：即便高态几乎完美预测宏观 ψ_e，仍按其实际 conditional microscopic width 归一化，不会把 residual 信号额外乘 1/sqrtχ 压小。

### A. exact gradient cost 与 high/other-only orthogonality

在给定 (X_e=t,ℋ=h) 的 marginal score，s_A^{(e,h)}=E[s_A|X_e,ℋ]，s_A^h=E[s_A|ℋ]。固定 t 对 h 的 annulus coordinate derivative:
  ∇_A F_h(t)=E[(1_{X_e≤t}−F_h(t))(s_A^{(e,h)}−s_A^h)|ℋ=h].
这是 actual conditional density derivative；无需 conditional high log-concavity。对 threshold indicator 的 conditional variance≤1/4，向量 Cauchy：
  ||∇_A φ||² ≤ E[||s_A^{(e,h)}−s_A^h||² | ℋ] .
点态 t 可任意，故实际 E||∇_A φ||²≤E||s_A||²。用 smooth threshold approximations 或 weak derivative 取极限，实际 score square-integrable 已证。由 conditional mean0 微分
  E[∇_A φ+φ s_A | ℋ]=0 .
因此令 w=T(∇_A φ+φ s_A)，**E[w|ℋ]=0**，对所有 measurable state-only vector f(ℋ) 正交，不仅 independent high motor 或平均高流。若取 ℋ=e^⊥，则剔除了任何不直接依赖该软坐标 X_e 的 current term。此比旧只 orthogonal to all high annulus functions 更强。另外分母
  E||w||² ≤ 4 ||T||op² E||s_A||² ≤ 4×9×28.02 V²κ² =1008.72 V²κ².

### B. conditional Fisher small-ball 给无 χ 损失的真正 soft-dependent EPR

两个条件 iid X_e,X'_e|ℋ，rank transform exact
  D_CDF=E[φ X_e]=(1/2) E|X_e−X'_e|.
令 J_h=conditional density t|h Fisher。该 scalar score = E[s_e|t,h]（分母 μ_h 不依 t），故 E J_h≤E s_e²≤25V。1D sup p_h≤sqrt(J_h)/2；for any t'，
  P(|X_e−t'|≤u|h)≤min(1,u sqrt(J_h)).
Integrate tail for u∈[0,1/sqrt(J_h)] ⇒ E|X_e−X'_e| |h≥1/(2sqrt J_h)；Jensen over actual h：
  **D_CDF ≥1/(4sqrt(E J_h)) ≥ .05/sqrt V**.
This does not require regular critical shape, conditional residual variance O(S), no endogeneity restriction. (If high variables include all other modes, conditional J averaged is exact E s_e².)

Now projected actual EPR rate
  J_CDF= V (E<j_A,w>)²/E||w||²
        = V a² λ_e² D_CDF²/E||w||²
        ≤ V E||j_A−E[j_A|ℋ]||² .
Insert strict constants:
  a² (.0043)² (.05)²/(1008.72) = 4.45422912... ×10^−12.
Hence **J_CDF >4×10^−12 κ²** eventual R (same scope as original curl geometry).
旧 47f64f7 unconditional high-only orthogonal lower was O(κ²/χ_e)，此处完全移除 χ_e denominator；甚至可对所有 other-except-one state functions 正交。超过旧 finite residual bound 的数学原因不是调参，而是 rank normalization captures actual conditional fluctuation scale, derivative cost 成为 high score Fisher 已支付的 quantity。

On a **truly proved** critical family L~ξ~R, physical independent T_corr~R^z, κ=1/R, one corr-box/time contribution
  **T_corr J_CDF ≥ c R^(z−2)**.
If actual z=2, this strictly guarantees a nonvanishing soft-dependent orthogonal EPR *projection*. If z>2, grows. z<2 does not establish nonzero limit. This is already robust against all independent high-only state currents, but **it is still not automatically the roadmap's analytic-background-subtracted total S_corr^sing**: even soft-dependent current may contain analytic gradient contribution at finite k, and frozen background scheme must independently be related to projection. Do not replace formal Gate D requirement with this new projection. True critical family and z not proved.

### C. high-state information vs truly irreducible EPR amplitude 的 quantitative trade-off

Without assuming conditional distribution variance retains S_e, conditional entropy bound gives
  h(X_e|h)≤ log(2e E[|X_e−t'| |h])  any scalar t'
(Laplace max entropy at fixed absolute moment; can prove by KL to centered Laplace). Take conditional iid t', average Jensen:
  D_CDF=(1/2)E|X_e−X'_e|≥ exp(h(X_e|ℋ))/(4e).
On true regular critical family whose normalized soft density has entropy bounded below, h(X_e)≥.5 log S_e−C (this explicit regularity need not follow from variance alone). Thus
  D_CDF ≥ c sqrt(S_e) exp(−I(X_e;ℋ)),
  **J_CDF ≥ c κ² χ_e exp(−2 I(X_e;ℋ))**, χ_e=V S_e.
Combine with unconditional κ² floor. ROUND27 true directional Fisher gives I(X_e;ℋ)≤.5logχ_e+C even if ℋ all other coordinates. This yields quantitative dichotomy:
- if actual hidden/other-mode state retains ≤(.5−δ)logχ_e+C bits-in-nats label info (δ>0), then truly orthogonal curl projection rate≥c κ² χ_e^(2δ), so per actual corr-time ≥c R^(z−2+2δ(2−η)). Even at z=2 amplifies by power.
- if high/hidden state almost saturates .5logχ_e label capacity, residual still at least κ²; cannot infer stronger power solely from entropy, but this is a physically substantive near-microscopic reconstruction property.
This connects actual conditional hidden encoding in Gate1 to Gate3 dissipation without substituting arbitrary UV background. New rank-CDF witness does not require access to this label via original sensor (ROUND33 said vanishing normalized predictive energy for fixed movie). Quantitative claimed power remains conditional actual entropy/static/z family.

No new trajectories; solely original actual curl, score, rank identity.

## 2 / 3. 有限 Hermite coefficient list 足以认证多项式精度的原 noisy movie KL（在 true finite moments candidate 下）

原 fixed Gaussian detector raw whitened movie Y=ε_R U_C+G, P/Q latent movie reversal, normalized latent all fixed finite p moments uniformly as ROUND29. Assume genuinely shrinking amplitude ε_R≍R^(−α), α>0（原 raw scaling conditional α=η/2, see below）。维数固定五帧。给任意目标绝对精度 R^-N，**一个固定且 finite 的 tensor degree D=D(N,α) 即可**，不需要 uniform exponential quadratic latent moment，也不假设 min possible degree dominates。

Proof uses ROUND29 cutoff max frame latent norm≤M_R=R^ν, 0<ν<α, symmetric under reverse and spatial symmetry; common tail probability p_R, all finite moment losses O(R^-L) arbitrary L. Central conditional Gaussian likelihood ratios L_c^± and tail mixture. For real ε, on |y|≤√(A log R) (A big fixed for target N),
  L_c^±(ε,y)=1+o(1) uniformly (ε M_R sqrt log R→0).
True tail weighted ratio p_R L_tail≤p_R exp(||y||²/2) since pointwise Gaussian exponent ε y·u−ε²||u||²/2≤||y||²/2; choose L in tail moments sufficiently big. Thus true ratios also 1+o1, and contrast differs from central by arbitrary polynomial small on this region. Pointwise KL integrand p log(p/q)−p+q = (1/2)(1+o1) φ_G Δ² there. Nonnegative integrand outside gives lower. For upper, mixture KL convexity, weighted tail Gaussian W2 O(R^-L), central Q_c/φ lower via true conditional moment Jensen; outside y ball Δ_c bound by exp(C ε M_R ||y||) has Gaussian L² tail O(R^-N) with A large. Consequently
  I_C = (1/2)(1+o(1)) ||Δ_c(ε)||²_{L²(φ_G)} + O(R^-N)
for arbitrary fixed N. Error may be stated as two inequalities with relative factor, not claiming relative precision if actual I_C superpoly.

Central U bounded ⇒ Hermite expansion exact L². For normalized *actual untruncated* tensor
  b_{d,C,R}²=(1/d!) ||E_P U_C^{⊗d}−E_Q U_C^{⊗d}||_F²
(the real ordered tensor norm, all time & mode indices), each fixed degree central coefficient differs by arbitrary O(R^-L), actual lower degree symmetry exact as ROUND27. On complex circle |z|=1/M_R, central contrast L²≤C (even ≤Cδ or variogram factor as previous), so degree>D remainder L²≤C(ε M_R)^(D+1). Orthogonality of distinct Hermite total degrees exact. Choose D such that 2(α−ν)(D+1)>N; then
  **I_C(R)=(1/2)(1+o(1))∑_{d=d_C}^D ε_R^{2d} b_{d,C,R}²+O(R^-N),**
  d_A=4, d_B=3.
This is a true **finite collection of actual frozen time-odd moment tensors** sufficient to certify polynomial error at arbitrary order if true standardized all p. No fitting order after seeing outcomes needed: choose D from desired R^-N and actual independent α lower, then bound every coefficient. It improves the earlier mere high/low KL moment witnesses by a controlled absolute remainder. Does not solve actual finite-frame tensor evaluation.

In particular if true exponents b_d²=R^(-γ_{d,C}+o1) (with identically zero/tiny superpoly handled as ∞) exist and I_C is polynomial, choose N>θ_C. Then exact exponent selection
  **θ_C = min_{d_C≤d≤D} [2d α+γ_{d,C}].**
No cancellation across distinct Hermite degrees; within a coefficient, different physical operator insertions may interfere and still require actual signed calculation. A term at d>d_C may dominate if lower degree's physical amplitude small. The original leading degree symmetry is **not by itself** a proof of Jp. For leading d=C only, sufficient to demonstrate every other degree strictly smaller at same raw readout exponent; finite list above gives a checkable criterion. This is not changing raw detector or making extra observations. Finite original R3 conditional A<B still separate.

## 3. 冻结两机制 ratio 在 true raw noise scaling 下必须区分 detector exponents；不能把任意正斜率判 Jp

重新核对 immutable frozen [TIRG_ROADMAP.md](https://github.com/starpacker/TIRG/blob/3de01628272d2c5e7be0a9622074008add409264/TIRG_ROADMAP.md) §2.2 explicitly 要求 physical sampling per τ_ξ、relative noise scaling 事前固定，以及 §2.3 observation rescaling 与 operator RG 同时计算。 [pages/08.md](https://github.com/starpacker/TIRG/blob/3de01628272d2c5e7be0a9622074008add409264/pages/08.md) 冻结 one-loop near four dimensions：
  θ_B=2−ε_RG/6+O(ε_RG²), θ_A=4−ε_RG/2+O(ε_RG²),
  d log(I_A/I_B²)/d logξ=ε_RG/6+O(ε_RG²).
其中 RG small epsilon 与 detector ε_R 区别。若只 square mechanism，先前比较声称最后斜率0，必须核对 observation scaling 是否已包含这一点。One-loop η=O(ε_RG²)，下述 raw detector effect 在 formal O(ε_RG) 不显现；进入 d=3 不可未经检查忽略。

实际 finite-box frozen detector metadata [35a4a9](https://github.com/starpacker/TIRG/blob/35a4a9/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_actual_low_path_KL_tail_unwhitened/FROZEN_SHARED_DETECTOR_PROVENANCE.md) 验证 R3/R5 static calibration copy forward 的 **same raw variances** (K9 .000747661916..., K18 .000438391614..., K45 .000223658745...) and .004 frame gap；这是 sensor design 字段，不能用独立 field-calibrated physical stats 作原零外场 data。依原工程到 physical field conversion raw X=√R ψ，若 true S_e∼R^(−1−η)，且跨尺度保持该 frozen raw variance，则 normalized noise amplitude parameter ε_R∼R^−η/2，α=η/2。若 future formal registered scale family instead fixes normalized SNR (α=0)，则下面额外项为0；不要自动把 finite development box 和 actual formal critical family 的 time/noise normalization 混为一谈。我们当前不作任何 protocol change；此是 mathematical interpretation audit。

Define for actual leading-dominated regime b3_B²∼R^−γ_B, b4_A²∼R^−γ_A after independent clock/operator propagation. Then exact exponent accounting
  θ_B=6α+γ_B, θ_A=8α+γ_A,
  **2θ_B−θ_A = 4α+2γ_B−γ_A**,
  **θ_A−θ_B=2α+γ_A−γ_B**.
For square mechanism at the level of *normalized latent moment amplitude squared*, b4_A²∼c (b3_B²)² (with nonzero scale-independent c), γ_A=2γ_B. Thus original raw ratio
  I_A/I_B² ≍ ε_R^−4 ∝R^(4α), raw slope =4α even though underlying square-normalized signal ratio is constant. For original fixed raw variance candidate α=η/2 ⇒ **spurious mechanism slope 2η** merely because detector Hermite degrees differ. Example η=.036 would produce ~.072 (illustrative, not measured in original model), a nontrivial fraction of near-d4 one-loop ε_RG/6 extrapolated .1667. It is not an independent Jp signal. Need not claim one-loop prediction violated; O(ε_RG²) detector effect can live in previously unspecified correction, formal relative SNR protocol might already avoid it.

For true normalized Jp mechanism b3_B∼R^−ω_J, b4_A∼R^−(ω_J+ω_p), γ_B=2ω_J, γ_A=2(ω_J+ω_p). Then
  raw θ_A−θ_B=2α+2ω_p,
  raw 2θ_B−θ_A=4α+2(ω_J−ω_p).
Original target θ_A−θ_B=2(Δ_E−Δ_σ) is correct for latent/normalized detector convention with α=0 and actual matched clock, not automatically raw ε_R diminishing. For raw fixed noise extra η. If different higher Hermite degrees dominate (finite list theorem above) replace d by actual minimizers. If h_R/τ varies, γs include clock factors (ROUND32), cannot interpret them just as coupling exponents.

Without altering raw data or changing acceptance, a **separate normalized mechanistic diagnostic** can be computed if leading d3,d4 really verified and ε_R independently fixed by true static amplitude:
  (I_A/I_B²) ε_R^4 ≍2 b4_A²/(b3_B²)².
Square case asymptotic constant, mixed case candidate physical slope 2(ω_J−ω_p). It is not a replacement for frozen raw KL slope/acceptance; must report both and specify original registered normalization. If formal prereg already includes same raw attenuation, compare to its actual prediction, not subtract twice. Still require same actual family, independent η,z、A quartic pair-power J² terms and full finite-frame moment certification. **A positive raw ratio slope alone no longer sufficient to claim proven Jp dominance** without this audit.

## Verdict

Strict original high/other-only-orthogonal curl projection >4e−12 κ² proved (χ denominator removed); true high-state information vs irreducible soft projection trade-off, finite Hermite moment list KL sufficiency, and detector/time-normalization caution are genuine progress. But actual original zero-field fixed-drive critical point & ξ family, nonzero finite frozen lag B coefficient ordering, independent z/θ and analytic-background-subtracted Σ_sing still not proven. The exact original Gate D remains OPEN, no confirmation-set access, no physical protocol modification.