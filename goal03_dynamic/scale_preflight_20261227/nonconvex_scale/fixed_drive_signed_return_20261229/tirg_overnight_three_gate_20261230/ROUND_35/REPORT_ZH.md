# 夜间并行轮 35：真实 soft current–clock 二分与高场重建；共有镜头条件 KL 的无大数相消 finite tensor 认证

**Gate D OPEN。** 原固定驱动零外场、原 frozen detector/五帧、原确认集不变；0 新物理积分。本轮将 ROUND34 条件 rank curl EPR floor 与 actual independent relaxation time 合成真正的软流时钟二分，并证明若该 projection 不增强，则原实际高 annulus state 必近乎完整地编码软坐标和其临界时钟。第二关给出直接针对 shared-channel 差额的有限 moment 认证，不必将两个较大的 full KL 近似量相减。

## 1/3. actual soft-coordinate current 与 high current 的不同矢量方向给可相加耦合证书

原 real soft e=first cos (κ=1/R), S_e=Var ψ_e, χ_e=VS_e. 定义真实独立 autocorrelation clock T_e 为 centered mode autocorrelation 首次降到 1/2 的 physical time（若实际采用其他 fixed threshold，同样更换常数，不从相机箭头反推）。只在真实 critical family 的 T_e 与路线路图 τ_ξ comparable/same exponent 时使用其 exponent，未假设已成立。

原 full stationary current j=b−∇logρ/V, soft contribution Σ_e=V E j_e²。此 scalar marginal stationary probability flux 严格 zero:
  E[j_e|ψ_e]=0 ,
所以 Σ_e 是 hidden-state-dependent current in soft direction，而非独立单变量 stationary Markov flow。注意 single-mode path 仍可有非 Markov time symmetry/arrow；Σ_e>0 不蕴含 observed scalar path arrow。

选 ROUND34 rank-CDF witness conditioning H 为 actual complete high annulus A（或 stronger all coordinates except e），其 projected rate J_CDF 满足
  J_CDF≥c κ², J_CDF≤V E||j_A−E[j_A|H]||² .
T deterministic skew in A，高输出向量子空间与 e 正交，故正贡献可相加：
  **J_bi,e := Σ_e + V E||j_A−E[j_A|H]||² ≤ Σ_full,**
  J_bi,e ≥ Σ_e + J_CDF ≥ Σ_e+c κ².
这个 soft-current + high-current-dependence measure 有明确物理含义；并非总 UV EPR floor。它不等于预注册 analytic-background-subtracted total S_corr^sing，不能替换正式判据。

### A. 即使 critical clock 假设 z≠2，也有 actual current–clock alternative

ROUND32 true Lyons–Zheng decomposition of normalized ψ_e:
  E(ψ_e(t)−ψ_e0)²/S_e ≤ C[(t/χ_e)+(t²Σ_e/χ_e)].
在 actual independently defined T_e，variogram=1 (或 fixed threshold constant), hence
  χ_e≤C T_e+C T_e² Σ_e .
若 T_e≤χ_e/(2C)，则
  **T_e Σ_e≥c χ_e/T_e**.
若 T_e large，则 high rank floor gives T_e J_CDF≥c T_e κ². 联立得到
  T_e J_bi,e≥c T_e κ² + c (χ_e/T_e)(1−C T_e/χ_e)_+ .
True finite-R nonreversible diffusion theorem, not relying on critical equilibrium FDT. For independently proved χ_e~R^(2−η), T_e~R^z:
- z<2−η: first term weak but **actual hidden-dependent soft-direction EPR per T_e ≥c R^(2−η−z)**, grows; fast decay despite large susceptibility requires irreversible current work.
- z≥2: rank-CDF high-current-dependent-on-soft projection over T_e ≥c R^(z−2), nonvanishing (strict growth z>2).
- possible unresolved narrow regime 2−η≤z<2. Both directions may be small on these lower bounds. Actual clock cannot infer z from our inequality; η likewise must independently measure. No-go claim about total singular EPR cannot follow merely from this projected rate even in first/second regime.

If Σ_e is known bounded or negligible, variogram gives actual lower clock as before; this theorem is useful opposite direction. It avoids declaring “without proving z=2 no dissipative content” while retaining roadmap independence.

## 1/3. actual high annulus static reconstruction vs genuine irreducible EPR enhancement：quantitative stronger dichotomy

Use rank-CDF φ=2 F_H(ψ_e)−1, D_e=.5 E|ψ_e−ψ'_e| (conditional iid on H). Original true curl & gradient denominator gives scale-sharp
  **J_CDF≥c V κ² D_e²**
without assuming normalized conditional density shape. H can be actual complete high annulus only (then genuinely test whether original UV high state carries soft signal). Let p(H)=E[ψ_e|H]. By conditional Jensen,
  E|ψ_e−p(H)| ≤ E|ψ_e−ψ'_e| =2 D_e .
Under actual regular candidate all fixed p moments of ψ_e/sqrt S_e, conditional p(H) same uniform moments. For any fixed p>2 interpolate L¹ and Lp:
  ||ψ_e−p(H)||₂/sqrt S_e
     ≤ C_p (D_e/sqrt S_e)^((p−2)/(2(p−1))).
No entropy assumption needed. Thus if actual high-only predictor leaves any fixed fraction of S_e unexplained, i.e. E Var(ψ_e|H)≥c_0 S_e, then D_e≥c sqrt S_e and
  **J_CDF≥c κ² χ_e**, T_e J_CDF≥c R^(z−η) on true critical scales.
This is stronger than the unconditional κ² floor. It uses actual reconstruction error, not assuming high variables independent.

Conversely suppose true T_e κ² χ_e diverges (e.g. z>η) but T_e J_CDF remains O(1) (or grows o(T_e κ² χ_e)). Then
  D_e/sqrt S_e ≤C sqrt[ T_e J_CDF / (T_e κ² χ_e) ]→0,
  ||ψ_e−p(H)||₂/sqrt S_e→0.
So **actual high annulus alone has near-perfect normalized soft reconstruction**, not simply a weak correlation or large number of high modes. For T_e J_CDF=O1 this same formula gives D/sqrt S≲R^{−(z−η)/2}. By stationarity error at any other time has same norm, hence actual normalized autocovariance
  sup_t | E[p(H0)p(Ht)]−E[ψ_e(0)ψ_e(t)] |/S_e→0,
and Var p/S_e→1. The high-only observable p(H) inherits the *entire normalized autocorrelation curve* on the same physical clock (including t=T_e/2). Since t before independent first threshold, E p(H0)p(H_{T_e/2})≥(.5−o1)S_e; 
  ||P_{T_e/2} p||₂ /||p||₂ ≥.5−o1.
Thus if T_e→∞ the actual high annulus **cannot** be uniformly fast mixing for all normalized high-only observables in this branch. True clamped high reference exponentially mixing theorem doesn't guarantee that of actual high marginal; this is the exact physical distinction. No use of actual conditional independent approximation.

Also with true normalized marginal entropy lower (ROUND34 condition) h(ψ_e)≥.5log S_e−C, Laplace Gini entropy bound D≥c√S_e e^{-I(ψ_e;H)} implies
  I(ψ_e;H) ≥ log(sqrt S_e/D_e)−C .
Hence bounded T_e J_CDF and true polynomial z>η impose **I(ψ_e;H)≥.5(z−η)log R−C**. At z=2 compares exactly to maximal actual Fisher capacity .5logχ_e+C=(1−η/2)logR+C: high annulus must near saturate this static information budget if no growing projection. At z>2 bounded projection already impossible. In remaining 2−η≤z<2 gap from A, if I≤(.5−δ)logχ_e+C then ROUND34 conditional amplification exponent z−2+2δ(2−η)≥−η+2δ(2−η). For δ>η/[2(2−η)] this projected soft-associated rate grows even there. If actual high encoding near maximal, no lower beyond dichotomy. These are meaningful EPR/clock/information tradeoffs, *not* claims about experimental sensor information; original fixed noise movie capacity small as ROUND33.

This strengthens first gate target: a regular genuine critical family either has physically measurable high-current dependence on soft mode in an orthogonal EPR projection, or the high annulus actually encodes its soft coordinate nearly fully and must participate in slow dynamics. To rule out the conditional reconstruction branch one needs actual high conditional population bound, not just high-only clamped fast gap.

## Gate 2. Exact conditional numerator for shared-channel KL—finite polynomial moment list suffices without subtracting two full KL

Original A,B share S=two common modes' whole frozen five-frame noisy movie, and each extra E_C. Immutable shared detector metadata previously checked; this is actual same shared law P_S,Q_S for both. Hence
  I_A<I_B iff Δ_A<Δ_B, Δ_C=I_C−I_S=E_{P_S} D(P_{E|S}||Q_{E|S})≥0.
ROUND26 conditional step certificate and ROUND14 extra heat flow complementary. ROUND34 finite Hermite expansion for full I gives relative error wrt full I; if Δ_C much smaller than I_S, subtracting two such approximations can falsely drown the signal. This round forms polynomial certificate **relative to actual conditional extra contrast**, exactly eliminating shared-only terms.

For fixed C write forward/reverse likelihood ratios rel standard independent Gaussian base φ_S φ_E:
  p(z;s,e), q(z;s,e) for joint, p_s(z;s), q_s(z;s) for shared marginals.
z denotes analytic detector amplitude; actual real ε_R from raw normalization. Define
  **N_C(z;s,e)=p(z;s,e) q_s(z;s)−q(z;s,e) p_s(z;s).**
Then conditional ratio difference exactly N/(p_s q_s). Also
  ∫ φ_E N_C(z;s,e) de =0 identically
because shared marginals are those of joint (analytic continuation valid bounded cutoff). Therefore no Hermite component involving only shared coords—actual exact conditioning rather than a profile regression.

### A. Actual conditional KL ≈ .5||N||² with arbitrary absolute tail precision, not full KL relative approximation subtraction

Use same ROUND34 explicit true normalized all fixed moments, shrinking amplitude ε_R∼R^−α, α>0. For any fixed N_target choose symmetric latent event max_{5 frames}||U||≤M_R=R^ν, 0<ν<α: tail mass & any fixed moments O(R^-L) arbitrary. Let central-conditional latent law P_c,Q_c, same mixture weight w=1−p_R. Its **shared marginal** is marginal of this joint central law (do not condition independently on shared cutoff). All means0 in each camera charge by symmetry. P_c/Q_c likelihood ratios central near1 on y-ball radius √(A logR), including shared p_{s,c},q_{s,c}; actual ratios differ from corresponding central ones uniformly on ball by O(R^-N_target) because tail weighted p_t≤p_R exp(||y||²/2). Pointwise KL divergence integrand p log p/q−p+q is locally Lipschitz on ratios [1/2,2], so **absolute difference** of original joint and central joint KL over this ball O(R^-N_target); same for shared (central marginal shares mixture weights). Outside: central integrand bounded via Jensen denominator and exp(Cε M_R||y||) Gaussian tail, actual mixture f-divergence integrand jointly convex → ≤w central tail + (1−w) tail-component integrand; weighted total tail-component KL≤Gaussian transport O(R^-N_target) (for shared, DPI). Choose A,L sufficiently. This proves
  |I_C−I_{C,c}| + |I_S−I_{S,c}| ≤ C_N R^-N_target,
therefore **|Δ_C−Δ_{C,c}|≤C_N R^-N_target** absolute, not uncontrolled full-KL relative error.

Now Δ_c conditional divergence integrand rel φ:
  p_{s,c} [ (p_c/p_{s,c}) log(p_c q_{s,c}/(q_c p_{s,c}))
                     − p_c/p_{s,c}+q_c/q_{s,c} ] .
On ball all ratios→1 uniformly, expansion =(.5+o1) N_c² pointwise (even small conditional difference; Hessian of f-divergence exact quadratic rate). Outside ball conditional KL integrand ≤ conditional χ²:
  p_s *((p/p_s−q/q_s)^2/(q/q_s)) = N_c²/(p_s q_s q).
Denominators ≥c uniform (Jensen conditional central latent mean0 globally for joint and shared ratios); N_c products exp(CεM||y||), Gaussian tail O(R^-N_target). Integrand nonnegative everywhere. Hence **Δ_C=(.5+o1)||N_{C,c}(ε_R)||²_{L²(φ)}+O(R^-N_target)**. The relative error is now wrt true conditional extra contrast, not full I_S. This is the needed subtraction-stable theorem.

### B. Explicit finite tensor polynomial to certify ordering

For joint/shared likelihood coefficients of original actual untruncated latent at ε=0 write
  L_{SE,n}^{±}(s,e)=<M_{SE,n}^{±}, H_n(s,e)>/n!,
  L_{S,n}^{±}(s)=<M_{S,n}^{±},H_n(s)>/n!,
Gaussian multivariate Hermite tensor, real ordered moments. These finite moments exist by true candidate. Define finite conditional numerator
  ℕ_{C,D}(ε;s,e)=∑_{n=0}^D ε^n ∑_{k+l=n}
                  [ L_{SE,k}^+ L_{S,l}^- − L_{SE,k}^- L_{S,l}^+ ] .
For central bounded latent, analytic product N_c(z) has uniform Gaussian L² on |z|=1/M_R (likelihood products ≤exp(C||y||+C)), Cauchy degree>D remainder norm O((ε M_R)^(D+1)). Choose D so (α−ν)(D+1)>N_target+margin (norm error, not just squared). Replace central finite moment coefficients by actual ones with arbitrary tail precision. Therefore
  **Δ_C(R) = (.5+o(1)) ||ℕ_{C,D}(ε_R)||²_{L²(φ)}+O(R^-N_target).**
All coefficients from true *original fixed frame* finite moments, no new sensor. Gram inner products of Hermite polynomials/products deterministic exactly computable. Each n coefficient integrates zero over E: joint coefficients marginalize to shared, inner k+l sums cancel exactly; ℕ has no shared-only terms. At n=d_C (A4/B3), leading polynomial is joint time-odd Hermite difference minus shared time-odd difference (for B3 shared exact0). At n>d_C, lower-order symmetric products appear; they can mix Hermite degrees, so do **not** declare the squared norm sum of squares by ε-order (only distinct true Hermite multiindices orthogonal after sum). Actual physical J²/Jp contributions within same moment may cancel, must evaluate them.

This is an implementable sufficient condition for original strict ordering across actual critical scales: compute bounded finite conditional numerator polynomials for A,B at true raw ε_R, certify their Gaussian L² squared gap larger than relative+absolute remainder. It directly isolates extra channel and avoids canceling inherited common time-arrow. If actual Δ_A or Δ_B polynomial small, choose N_target larger than exponent and D accordingly. Full KL exponent formula ROUND34 still applies; if formal frozen ratio I_A/I_B² is desired do not replace by extra-only without explicit separate diagnostic. Need true actual finite-frame moments/exponents, not supplied by symmetry alone.

### C. physical implications for J² versus Jp and rate

The sign I_A−I_B is exactly sign Δ_A−Δ_B; conditional numerator is centered in extra detector given shared movie base. In leading degree, ROUND27 extra A pair-power classes remain after common removal; at next degrees **shared C_S only appears via analytic product corrections** explicitly retained. Thus a “shared subtraction removes all J²” argument fails even more strongly: both genuine extra quartic pair-power terms and shared-conditioned higher-order mixing can compete. If leading extra A/B d4/d3 verified, raw detector amplitude audit ROUND34 applies; else actual minimizers of conditional polynomial must be measured/proved. No automatic dynamic rate equivalence: longer histories define different shared conditional numerator with additional frames, whose coefficients may include new time lags. Need uniform filtering/mixing and independent true physical clock, not merely five-frame exact KL.

**总结**：actual conditional rank EPR now yields clock/current and high reconstruction equivalences useful for Gate1/3; exact shared-conditioned finite moment KL certificate directly targets Gate2 without common-mode subtraction artifact. All three remain OPEN. No new physical integration, no confirmation opening and no changed target.