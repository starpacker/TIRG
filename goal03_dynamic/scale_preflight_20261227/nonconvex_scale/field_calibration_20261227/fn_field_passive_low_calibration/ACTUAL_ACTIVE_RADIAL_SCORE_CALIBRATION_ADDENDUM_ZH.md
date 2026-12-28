# 原 active marginal 的径向 score gap：真实 current/score 额外项与功率传播

继 ACTUAL_PASSIVE_CALIBRATION_GAP_POWER_PROPAGATION_ZH.md。现为同一真 fixed nonzero drive stationary ρ，不从被动 BL 转移。只用实际 smooth density/weighted current stationarity、原 polynomial drift、低 modes translation symmetry、true Markov contraction；无新物理积分或确认。

## 1. Factor audit and radial source convention

Each complex mode X_i=(q_i1+i q_i2)/sqrt2, S_i=(q_i1²+q_i2²)/2, ∇_{q_i}S_i=q_i, Γ(S_i,S_i)=2S_i, Δ_{q_i}S_i=2. Low marginal of joint b,c phases uniform conditional powers since independent translation charges. Let λ_i=−∂_{S_i} log p(S_b,S_c), thus marginal log score ∇_{q_i}logρ_L=−λ_i q_i. Gradient/Hessian of −logρ_L has pair trace 2(λ_i+S_i∂_i λ_i). True radial probability integration E[S_i^n λ_i]=n E[S_i^{n−1}] for n≥1 with actual quartic tails/cutoffs; in particular E S_i λ_i=1. This is a marginal **score**, not necessarily conditional physical drift in joint S_b,S_c law (radial marginal current can circulate). For single S_i, conditional radial current mean vanishes, restoring equality to projected drift.

Full score a_i=∇_{q_i}logρ=b_i−v_i; define **C_i^ρ(L)=Tr Cov(a_i|X_L)**. Then conditional Jensen/variance decomposition exact:
 E|a_i|² = 2 E[S_i λ_i²]+E C_i^ρ,
 E[S_i|a_i|²]=2E[S_i² λ_i²]+E[S_i C_i^ρ].
For low normalized power f_i=S_i/P_i−1 and reversible actual Sρ=Δ+a∇, high-centered residual variance
 ||Q_H Sρ f_i||² = E[q_i^T Cov(a_i|L) q_i]/P_i² **≤** (2/P_i²) E[S_i C_i^ρ].
This is inequality, not equality to trace: phase equivariance still permits different conditional radial and tangential variance. Same inequality in passive proof with force covariance. Low residual and high residual orthogonal; no factor-of-two overcount.

## 2. Actual score gap with exact mode-current divergence; no second logtail proof needed

Original physical drift b_i= deterministic gradient part plus active quadratic β_i. For a cosine/sine pair the active Jacobian trace is exactly zero pointwise:
 div_{q_i}β_i=2g∫∇φ·(e_cos∇e_cos+e_sin∇e_sin)=0,
 since e_cos²+e_sin²=2. Uniform H has no derivative. Thus actual div_i b_i=−2(K_i+r)−u Z. Score divergence div_i a_i=div_i b_i−div_i v_i as weak identity. By true stationary score IBP with actual polynomial tail (do not differentiate unspecified tail remainder), 
 E|a_i|²=−E div_i a_i=2(K_i+r_eff)+E div_i v_i.
 Here r_eff=r+(u/2)E_ρ Z is actual active quantity.
The current divergence expectation is a weak pairing E div_i v_i=−E[v_i·a_i], legitimate by actual score/current polynomial growth and cutoff. No need pointwise bound on second derivatives of logρ.

Combine with section1, P_i=E S_i:
 **δ_i^act:=K_i+r_eff−1/P_i+½E div_i v_i
       =E[S_i(λ_i−1/P_i)²]+½E C_i^ρ≥0.**
Unlike passive δ, δ_bare=K+r_eff−1/P need not positive. Current transfer can change even if scalar renormalized mass/covariance held fixed. Sum over all real modes of E div v=0 by weighted solenoidality (test logρ with cutoff), but each mode contribution need not vanish. No global current smallness assumption.

For completeness conditional radial trace is distributionally
 ∂_{S_i}(S_i λ_i)=K_i+r_eff+(u/2)(E[Z|L]−EZ)+½E[div_i v_i|L]−½ C_i^ρ.
Derivation: actual marginal negative-score Hessian equals E[−Hess logρ|L]−Cov(a_L|L) weakly, insert actual div_i a_i, then real-pair radial trace factor 2. This is conditional identity; integrated results above require only first score IBP and are rigorous under stated polynomial domain.

## 3. Actual even-power weighted defect and Sρ propagation

Weighted score IBP:
 E[S_i|a_i|²]=−E[S_i div_i a_i]−E[q_i·a_i]
 =2(K_i+r_eff)P_i+u Cov(Z,S_i)+E[S_i div_i v_i]+2,
 since E[q_i·a_i]=−2. Combine actual marginal variance split and E[S_i² λ_i]=2P_i. Completing square gives exact
 **W_i^act:=M2_i−2+P_i(K_i+r_eff−1/P_i)+(u/2)Cov(Z,S_i)+½E[S_i div_i v_i]
      =½E[S_i C_i^ρ]+E[S_i²(λ_i−1/P_i)²]≥0,**
 M2_i=E S_i²/P_i². Weighted current term also has exact first-score form
 E[S_i div_i v_i]=−E[q_i·v_i]−E[S_i v_i·a_i]=−E[S_i v_i·a_i]
 because E[v·∇ S_i]=0 by true weighted divergence. Thus no unpriced Hessian in the scalar requirement; physically measurable signed mode current-score covariance remains. Equivalently W_i^act=M2−2+P_i δ_i^act+u/2 Cov(Z,S_i)+½Cov(S_i,div_i v_i).

Projection of actual symmetric generator Sρ gives
 Π_L Sρ f_i=−(2/P_i) f_i−(2/P_i)S_i(λ_i−1/P_i).
Orthogonal low/high residual split with section1 inequality proves
 **||(Sρ+2/P_i) f_i||₂²≤4 W_i^act/P_i².**
This is a true actual ρ symmetric form statement, not passive Gibbs transfer. But original physical generator L=Sρ+T, T=v∇, so
 ||(L+2/P_i) f_i||₂≤(2/P_i)√W_i^act+||T f_i||₂.
Actual full Markov contraction gives Duhamel at fixed frame gap:
 **||P_h^actual f_i−e^(−2h/P_i)f_i||₂
 ≤(1−e^(−2h/P_i))[√W_i^act+(P_i/2)||T f_i||₂].**
No global spectral gap assumed and no actual marginal Markov approximation. The true mode current (T f_i=q_i·v_i/P_i) is precisely the unpriced additional physical directional source; its signed cross and memory terms remain necessary for b,c arrow. Diagonal damping control alone doesn't imply pJ, and using ||T f|| can be conservative vs actual signed cancellation.

These are actual testable weighted statistics and current transfer requirements. Scalar r_eff, correlation length ratio, μX0 leave δ_i^act and W_i^act current-score terms free; even passive δ averaging not sufficient for weighted power. No proof of critical uniform bounds, fixed h nonzero or Gate D. Zero new integrations.
