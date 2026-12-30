# 夜间并行轮 16：真实临界隐藏反馈必须成为高频复合量的低频发散；力方差与零模非平衡流的精确 trade-off

**Gate D OPEN。** 不再仅提高 .0356 的 necessary floor，而是把真正的总体上界缺口压缩成可识别的高频复合 susceptibility / rank / current 条件，并推导原观测预算的限制。零新增物理积分，不改 mass、驱动、cutoff、相机或确认门槛。

## Gate 1 — 一个有真实物理内容的 hidden-composite 低频发散定理

原 actual zero-field fixed-drive 3D M1，假设真正 regular slow critical family（S=Var q→0, χ=VS→∞、微观固定时窗 standardized q slowness），以及常规临界静态有限尺寸谱的**明确候选条件**：η∈(−1,2)，S≈R^(−1−η)，每个需要的固定有限概率矩阶 p 有
```
||ψ_k||_{L^p(μ)}≤C_p R^{−(1+η)/2}(1+|k|)^{−1+η/2}, k≠0,
||W||_p≤C_p sqrt(S), W=q−Eq.
```
这不是从有限静态预检拟合或假设已经验收的幂律。令 K_R=R^α（取整），0<α<min(1/2,(1+η)/(3+3η/2))；L=P_{0<|k|≤K_R}X, H=P_{|k|>K_R}X，m=Eq。以下四个项都在同一个 actual invariant law 中，原 H_m=aG−mA/6−C/18，A=∫(X−q)²,C=∫(X−q)³。精确分解：
```
H_m = H_L + H_near + H_hi + H_cross,
H_L = a∫|DL|² −m∫L²/6−∫L³/18,
H_near = −∫L²H/6,
H_hi = a∫|DH|²−m∫H²/6−∫H³/18,
H_cross = −∫L H²/6.
```
H_near only uses H modes with K_R<|k|≤2K_R exactly by Fourier charge. By Minkowski for squared fields, || ||L||₂² ||_p≤C R^(−1−η)K_R^(1+η), and same bound for ≤2K_R band. Gradient energy gains (K_R/R)²; cubic and near cubic are bounded via deterministic ||L||∞≤C K_R^1.5||L||₂, Hölder. Therefore
```
||H_L||₂ + ||H_near||₂
 ≤C [R^(−1−η)K_R^(1+η)+
      R^(−3(1+η)/2)K_R^(3+3η/2)] = o(sqrt(S)).
```
In the cubic terms the norm outside integral denotes probability L²; no Gaussian independence. This removes a **growing polynomial-size infrared block**, not just a fixed first shell or the 3 measured modes.

True zero-mode second-moment identity gives
```
E[W H_m]/S = −1/χ + τ + E[W q³]/(18 S) + E[W² A]/(6 S).
```
Under candidate moments q→m and E[W q³]/S=3m²+o(1). To handle E[Z² A] with Z=W/sqrt S, use actual ROUND12/15 Λ_f≥.098 on every fixed positive-mass bounded Lipschitz normalized q weight f. Choose f truncated Z² and later let cutoff→∞; uniform candidate higher moments and A≥0 pay tail (negative τ+m²/6 bounded below). Thus E[Z²(τ+m²/6+A/6)]≥.098−o(1). Consequently
```
E[W (H_hi+H_cross)]/S ≥ .098−o(1).
Var(E[H_hi+H_cross|q]) ≥ (.098²−o(1)) S.
```
This explicitly excludes the usual **short-range/self-averaging high-composite background hypothesis** for a real candidate. Define local density
h_rem(x)=a|DH|²−mH²/6−H³/18−L H²/6. Its actual spatial average is H_hi+H_cross. Translation invariance and normalized physical torus coordinate y=Rx give
```
(2π)^−3 ∫_{physical box} Cov(h_rem(0),h_rem(y))dy
       = V Var(H_hi+H_cross) ≥ (.009604−o(1)) χ.
```
This is a **signed integrated covariance divergence** of a composite containing wavevectors above R^α, if a true regular scale family exists. It does not say H itself has unbounded low-mode spectrum: opposite wavevectors form a low composite. A volume-uniform actual upper on this susceptibility, even after cutoff K_R grows, would rigorously exclude that family. This is substantially more targeted than a generic global force-variance upper.

Sharper either/or: since each piece is real, at least one of E W H_hi/S or E W H_cross/S ≥.049−o(1). In the hi branch the *pure* high-only composite susceptibility diverges ≥(.049²−o)χ. In the cross branch define Q_L=P_{0<|k|≤K_R}(H²−E H²). Mean/zero coefficient irrelevant to L, so
```
|E W ∫ L H²|² ≤ E[W² ||L||₂²] E||Q_L||₂²
                 ≤ C S² K_R^(1+η) E||Q_L||₂².
```
Because |E W ∫LH²|≥(.294−o)S, actual high-high low-composite power must satisfy E||Q_L||²≥c K_R^(−1−η). For comparison, uniformly bounded per-mode connected high-square power V E|Q_k|²≤C would give O(K_R³/V), incompatible since α(4+η)<3 in the stated range. Thus one can close a no-go for this family by proving *both* uniform pure-high composite susceptibility and this uniform per-mode high-square bound. Both are real population quantities, not independent Gaussian substitutes; neither supplied by current R5 receipts. The result localizes the required critical operator mixing and explains why reducing the finite q-force risk alone does not answer the question.

## Gate 1 / 3 — 精确 full-state q current / conditional force / score trade-off

At any finite R let g(q)=E[b_q|q]=s_m(q)/V (one-dimensional marginal stationary zero flux), r=b_q−g, h=s_q−s_m, C=E_f[r h], D=V E_f r², K=E_f h²/V, J=V E_f j_q². Here E_f any q-only weight; r,h have zero conditional means, j_q=r−h/V. Exactly
```
J=D+K−2C,  DK≥C²,
J≥(D−C)²/D, and also J≥(K−C)²/K.
```
Previous actual regular critical transfer gives C=Λ_f+o(1) with Λ_f≥.098 and D>.0356. This is a joint **necessary feasible region**, not only a floor. For example, if actual D≤.04 (unproved population upper), then J≥.0841−o(1); if D approaches .0356 with C≥.098, J≥.109375−o(1). Conversely if true J≤.001, C≥.098 implies D≥.088587886−o(1), by quadratic roots; J→0 would force D−C→0 and hence D≥.098−o(1). Thus any claim that irreversible q current vanishes at a regular fixed point needs a much larger microscopic hidden force risk than the nominal finite R4/R5 values. This is a strict trade-off and gives an independent falsifiable test of the hypothesized critical route. J is **full-state q component of EPR**, not q marginal film KL (q marginal stationary current zero), and not background-subtracted singular EPR. The q contribution per independent true correlation time would be J Tξ, so under small-D branch it cannot vanish.

In actual stationary unweighted path law, compare mathematically to admissible auxiliary law replacing only b_q by g̃(q), same full diffusion covariance 2/V, identical initial law and all hidden drift unchanged. (No physical acquisition or changed protocol; this is a relative-entropy comparator.) For finite horizon and well-posed drift-change law, path Girsanov gives
```
D_KL(P_[0,T]||Q^g̃_[0,T])=(V/4) E_P∫_0^T (b_q−g̃(q))² dt
 ≥ T D/4.
```
L² minimizer is g; if using bounded smooth approximants, infimum same by density and nonexplosive localized drift-change. Hence in regular slow unweighted family **any instantaneous q-only Markov closure which also purports to preserve the full hidden path law** loses ≥.0089 nat/unit physical time (asymptotic strict). This does not imply the q marginal alone cannot become Markov on long times: data processing may hide this KL. It is a precise operational meaning of the necessary hidden force risk.

## Gate 1 / 3 — growing joint slow block 的真实 hidden feedback rank 下界

Take d_R real Fourier low coordinates U with |k|/R→0 uniformly. True joint marginal Fisher I_U. Conditional drift g_U=E[b_U|U] and r_U=b_U−g_U, h_U=s_U−s_U^m. Matrix C_U=E r_U h_U^T. Differentiating conditional expectation and using translation invariance gives E ∂_U g_U=−diag(9|k/R|²+Λ)+C_U. Integrated marginal stationary equation gives E div g_U=−I_U/V (even non-reversible: marginal current orthogonal to marginal score). Therefore exact
```
tr C_U = Σ(9|k/R|²+Λ) − I_U/V .
```
For a genuinely regular *joint* growing critical marginal with I_U/(V d_R)→0 (individual univariate scaling is insufficient), Λ≥.098 implies tr C_U>.097d_R. Actual full score covariance is diagonal in real Fourier pairs by translations; for soft h→0, Λ≤1.285 and Y≤59.38 gives ||E h_U h_U^T||op≤1.6V eventually. Actual E||b||²<32.217 from ROUND12. For rnk=rank(C_U), matrix Cauchy and nuclear-vs-HS give
```
(tr C_U)² ≤ rnk ||C_U||_HS²
          ≤ rnk ×1.6 V E||r_U||².
rank(C_U) ≥ .00018 d_R²/V,
V E||r_U||² ≥ .00588 d_R²/rank(C_U).
```
The actual rank may grow, but a fixed finite-dimensional proposed hidden feedback mechanism is excluded if d_R≫sqrt V and the stated true joint Fisher property holds. If additionally average conditional risk per mode≤.04 (not established), at least .147 d_R rank is required. This rigorously connects macro critical band with necessary number of independent microscopic response channels, rather than treating sole zero-mode cancellation as sufficient evidence of a 3D fixed point.

## Gate 2 — 原固定读出预算不可能直接复原上述临界隐藏信息

For current A/B with original q excluded, fixed raw detector noise, raw amplitude conversion sqrt R and 5 frames, any actual label Z0→latent movie U→noisy Y gives I(Z0;Y)≤I(U;Y)≤.5 E||whitened (U−EU)||². Under the actual candidate spectral assumption above this is O(R^−η) for the original fixed 3 modes (η>0 implies vanishing state-label capacity, not necessarily zero time-arrow KL at finite R). This cannot reproduce the diverging hidden-history q decoder information already proved under regular slow criticality. The statement is **not** an ordering of IA and IB.

For an analytical class of any d distinct nonzero Fourier probes at a uniform positive fixed raw noise floor, same number of frames, power bound is at most C R^−η d^((1+η)/3): maximize the radially decreasing bound by the d shortest lattice vectors, sum shells of k^(-2+η). Thus to decode a regular soft label with fixed positive success probability and polynomial precision (which requires ≥c log R MI by prior small-ball proof), necessarily d≥c R^(3η/(1+η))(log R)^(3/(1+η)) for η≥0. No new detector is introduced. This is a conditional resource scaling distinct from the time-direction discrimination cost; true KL comparison still uses ROUND14/15 signed posterior mean/lower and transport upper. No actual critical clock, B cubic fixed h certificate or Jp vs J² competition closed.

## Verdict

Three gates remain OPEN. The true .0356 floor already overtakes finite nominal risk; the next real mathematical debt now has explicit *composite correlation* form: show actual H_hi susceptibility and high-high Q_L power both uniformly bounded, or show true divergent critical mixing and obtain independent physical clock. Without either population theorem neither actual first gate nor original IA<IB/exponents may be promoted. No new integration, no user communication during overnight unless all PASS.
