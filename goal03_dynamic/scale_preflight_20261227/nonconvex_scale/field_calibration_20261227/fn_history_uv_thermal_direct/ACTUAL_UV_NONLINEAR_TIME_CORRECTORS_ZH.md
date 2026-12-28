# 真实 bracket 非线性第二正确子：边界和 martingale 可消，thermal trace 显式，真反馈未闭合

继 ACTUAL_UV_BRACKET_TIME_CORRECTOR_ZH.md。实际原 physical Galerkin、固定 η 高壳、r 可能为−O(R²)，无 Gaussian steady 替换、无物理积分。用同一已证真实参数包 u=R/3,g²=3/(2500R), |r|/R²≤.17、EZ^m=O(R^m)、E Z^l Q²=O(R^(l+4))（由实际 Pφ³ weighted moment）、E Z^l∫|∇φ|⁴=O(R^(l+6))。以下 centered 全余项 o(1) 未证。

## 1. 精确动力学数学正确子（连 mass 一起处理）

对 root bracket residual，W=diag(a_p/K_p), a symmetric, 0≤a≤1, support |p|≥ηR。C_I=∫ (Wφ) φ³, U_I=∫(Wφ)|∇φ|²（原 sharp projector 保留于代数 pairing）。取 η>sqrt(.68/9)≈.275、固定不随 R。这是数学高壳分离，不改变实际物理壳或协议。定义 φ_t=e^(−Kt)φ（仅线性代数函数，非物理路径），
 Ψ_C(X)=∫_0∞ C_I(e^(−(K+r)t)X)dt,
 Ψ_U(X)=∫_0∞ U_I(e^(−(K+r)t)X)dt.
每个 monomial 至少一条 high leg，次数 d=4/3，总线性 rate ΣK+d r≥(9η²−.68)R²>0。因此 polynomial exact inversion，虽然低模线性本身不稳定。沿此线性数学 flow 微分：
 (K+r)X·∇Ψ_C=C_I, (K+r)X·∇Ψ_U=U_I.
实际 L 仍包含全部原 nonlinearity N=−(u/6)Pφ³+gP|∇φ|²+H e0，故
 L Ψ_F=−F+ΔΨ_F+N·∇Ψ_F, F=C_I or U_I.
真实时间积分
 ∫F=Ψ_F(X0)−Ψ_F(Xt)+M_Ψ(t)+∫[ΔΨ_F+N·∇Ψ_F],
 M=√2∫∇Ψ_F·dW（实际同一物理过程）。
没有将 actual path 当线性流。该选择准确吸收直接 r mass term，避免 r Ψ 的额外发散界。

## 2. 严格真界：corrector 边界、martingale vanishing

Heat 在 torus 上 L4 contraction（用于 φ_t、∇φ_t，既有 Fourier 支撑不扩大）。W support high, ||W φ_t||₂≤C R^-2 e^(−9η²R² t)||φ||₂。仅对已 bandlimited 的 Wφ_t 或 variation v 用 smooth reproducing kernel Nikolskii ||f||₄≤C R^(.75)||f||₂，不假定 sharp ball Lp bounded，因此
 ||W φ_t||₄≤C R^-1.25 e^−...√Z.
Then |C_I(φ_t)|≤C R^-1.25 e^−...√Z Q^.75 (Hölder 4,4/3). |U_I(φ_t)|≤C R^-2 e^−...√Z||∇φ||₄² (pair L²). Multiply e^(−d r t) 仍指数快。Integrate dt contributes R^-2:
 ||Ψ_C||_{L²ρ}≤C R^-3.25 (E Z Q^1.5)^.5=O(R^-1.25);
 ||Ψ_U||₂≤C R^-4 (E Z∫|∇φ|⁴)^.5=O(R^-.5).
Gradient derivative against arbitrary bandlimited real unit direction v: derivative C first Wv term ≤R^-1.25 Q^.75; second 3Wφ φ² v ≤R^-.5√Z Q^.5, each with high exponential. derivative U first Wv term ≤R^-2||∇φ||₄²; second 2Wφ ∇φ·∇v ≤R^-.25√Z||∇φ||₄ by ||∇v||₂≤C R. Integrate dt and true moments, obtain
 ||∇Ψ_C||₂=O(R^-1), ||∇Ψ_U||₂=O(R^-.25).
Bracket coefficients g²u=O(1),g³=O(R^-1.5). At each fixed T, actual stationary boundary L² O(R^-1.25),O(R^-2) respectively. Doob squared sup of coefficient×M_Ψ = O(R^-2),O(R^-3.5). No full path sup bound for boundaries asserted. Thus exact nonlinear correctors transfer time residuals to trace/feedback; these boundary and martingale pieces really do vanish, but do not infer ∫centered F→0.

## 3. Trace: exact quadratic thermal correction; active cubic trace vanishes

For real Fourier orthonormal basis e_i, Σ e_i²=N, Σ |∇e_i|²=Tr K, Σ (W e_i)e_i=Tr W, Σ W e_i∇e_i=0 by translation and ± symmetry. Same for heat weights. For U=∫(Wφ)|∇φ|², two Laplacian terms: 2∫ Wφ Σ|∇e_i|²=0 (W zero mode), and 4∫Σ W e_i∇e_i·∇φ=0. Hence Δ Ψ_U=0 exact including nonzero r heat prefactor.
For quartic:
 Δ Ψ_C=6∫_0∞ e^(−4rt) [
  Tr(e^(−2Kt)) ∫(W φ_t)φ_t +Tr(W e^(−2Kt)) ∫φ_t²]dt
 = Σ_s γ_s |X_s|² ,
 γ_s=3 Σ_p (W_s+W_p)/(K_s+K_p+2r).
Every nonzero numerator has one high leg; denominator positive with chosen η. This is **explicit positive quadratic thermal operator**, no fourth-order trace uncertainty. Uniform γ_s≤C/R (W≤CR^-2,N=O(R³), denominator≳R²), hence ||ΔΨ_C||₂≤C ||Z||₂/R=O(1). For each fixed s, W_s=0 eventually; if r/R²→r_* and sharp shell a_p as in root bracket (boundary O(R²) modes), then
 R γ_s → 3∫_(η≤|v|≤1) [9|v|²(9|v|²+2r_*)]^-1 d³v.
This derives genuine thermal quadratic component at next correction, with no Gaussian factorization. However all high s have generally different weights. Trace is not a single scalar deterministic mass renormalization without additional actual thermal spectral concentration/matching. It can be separated as this exact quadratic operator (or subjected to the root first kinetic corrector again), not discarded or declared centered o(1). No trace from active cubic correction.

## 4. Genuine feedback obstruction, not a stationary counterexample

Remaining (−u Pφ³/6+gP|∇φ|²+He0)·∇Ψ not controlled by these vanishing Dirichlet norms: actual global nonlinear drift L²=O(R^2.5) so Cauchy gives positive powers, and centered same. Existing local signed L4/3 shell estimate requires separately true propagated dual regularity. There is no generically small parameter from local polynomial degree: natural high field amplitude sqrt R, K∼R², u∼R, g∼R^−.5 makes kinetic, quartic, active all order R^2.5 pointwise on admissible configurations.

Explicit deterministic source fixture showing moment-growth bounds alone cannot force pointwise o(1): take actual bandlimited normalized real cosine φ=x e_q with x²=R; q/R strictly interior high and >1/3, 3q outside W_R, so a_±q=1 for fixed observed k/R→0. Then Z=x²=R, Q=(3/2)x⁴, Pφ³=(3/2)x³ e_q (all compatible with previously protected actual moment *growth magnitudes*). C_I=(3/2)x⁴/K, Ψ_C=C_I/[4(K+r)], hence actual quartic feedback
 −(u/6)∇Ψ_C·Pφ³=−3u x⁶/[8K(K+r)],
 strictly nonzero O(1) on scaled configuration (u=R/3). No physical sampling or claim that stationary measure concentrates here.

Active cubic fixture: p=(m,m,0),q=(−m,0,m),l=(0,−m,−m), equal radius θR>max(η,1/√3)R and <R asymptotically, X on six ±legs=s=sqrt(R/6), all other zero. Each ordered neutral triangle coefficient W_p(-9 q·l)=1/2, 12 triangles (±), so U_I=6s³ and Ψ_U=2s³/(K+r). Other derivatives of Ψ_U vanish at fixture: possible sums of two present legs either ±present or 0 or outside R (difference length sqrt3 θR and double length2θR), zero derivative zero since W0=0 and ∇ zero. Each retained cubic force C_p=15s³ (3 same-pair and 6 per each other opposite pair). Directional derivative d_s Ψ_U=6s²/(K+r). Therefore actual quartic feedback in cubic corrector
 −(u/6)∇Ψ_U·Pφ³ = −15u s⁵/(K+r).
After bracket coefficient g³ this is still nonzero O(1). This is exact mathematical configuration, not a true stationary distribution nor proof of failure of actual centered concentration. It establishes need for actual conditional time averaging or signed cancellation, beyond pointwise/radial moment growth.

## 5. Precise remaining claim

The true high shell nonlinear time fees can now be split exactly:
 (i) boundary and martingale pieces proven o(1);
 (ii) quartic positive quadratic trace explicitly isolated, active cubic trace exactly zero;
 (iii) actual higher-order potential/active feedback unpaid, including its centered time variance.
Need actual high-mode conditional generator coercivity or signed stationary source matching to absorb (ii),(iii). No assumed Gaussian Wick nor passive conditioned gap substituted for actual active inverse. No bracket concentration theorem, temporal-symmetric noise claim, critical p/J conclusion, or Gate D PASS. Zero new physical integrations.
