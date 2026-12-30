# B06 — critical low-frequency source debt in a finite explicit nonlinear polynomial
2026-12-30. Original zero-field fixed drive, −.234≤τ≤0, using the true round5 restoring and moment envelopes. Builds on B06_SOURCE_EXACT_DIRICHLET_CANCELLATION_NORMAL_FORM.md and B06_CURRENT_POWER_STATIC_SOURCE_EQUIVALENCE.md. Goal is to narrow the nonlinear residual at the actual critical scale without requiring density score derivatives.

## 1. A growing susceptibility with ordinary current power implies a quantitative shrinking frequency window
Assume a candidate actual family with S=Var(q)→0, χ=VS→∞, V S²→∞, and P(v_q)=O(1/V). The last condition is a hypothesis to verify, not an assumed global mixing rate. The exact current/variogram equivalence gives D_T=O(1/V) at the fixed collaborator restoring time T. Its spectral kernel for W=q−m is
 D_T=2∫[1−sinc(Tω)] dν_W(ω).
For 0<Ω≤1/T, the kernel on |ω|≥Ω is bounded below by c_T Ω² (small-argument Taylor and sinc bound away from zero as in the current-power proof). Thus
 ν_W(|ω|>Ω)≤C/(VΩ²).
Take Ω=V^(-1/4). Then ν_W(|ω|>Ω)=O(V^-1/2)=o(S) precisely because V S²→∞. This gives the true zero-mode slow spectral concentration with Ω²=o(S), not an inferred dynamical exponent. Let P denote orthogonal two-sided stationary time spectral projection to that band.

The collaborator's signed low-band restoring inequality (round5 POWER §6 / AUDIT_DEEP) then gives
 **liminf Re E[(PW)* P H_m]/S ≥ d>0**
 in this family, with d the actual long-window constant (.0002 for deepest mass window). A high-current-power candidate instead belongs to the other branch of the actual current/source equivalence and must be analyzed separately.

## 2. Exact removal of the time derivative of the explicit Poisson polynomial
Use the previous g=g₂+g₃, comparison mass ℓ=Λ>0, and actual N_H as there. The true polynomial identity is
 δH_m=−L g+δ(N_H·∇ηg).
It has no unknown density derivatives. The radial high-moment envelope gives E g²≤C: g₂ is bounded by C A, g₃ by C||η||₃³ via the torus heat representation and bounded ∫η⁴ high moments. We already proved D₀ E||∇g||²≤C/V.

In the stationary distributional temporal equation d g=L g ds+d M_g, the derivative noise of M_g has flat spectral covariance (orthogonal martingale increments, deterministic test kernels, E quadratic variation density 2D₀ E||∇g||²). No claim of independence from g is needed. By spectral smoothing of finite-variance stationary processes, or first convolving with smooth finite-measure Fourier multiplier and taking a band limit,
 ||P Lg||₂²≤2Ω² Var(g)+C Ω D₀ E||∇g||².
For example the second term follows from the deterministic convolution Itô isometry, squared L² kernel proportional to Ω. At Ω=V^-1/4 this is O(V^-1/2)+O(V^-5/4)=o(S).
Consequently in the specified genuinely slow candidate
 **liminf Re E[(PW)* P(N_H·∇g)]/S ≥ d.**
The nonlinear pairing is a known polynomial of original field with fixed heat-resolvent weights. The bare source pair terms/explicit time-derivative can no longer supply the required response. This deduction uses actual current *power* not its stronger instantaneous square, and does not require Var(g)=O(S).

## 3. Keep the explicit q dependence separate
Write H hidden field η, A=∫η², C=∫η³, W=q−m. The exact N_H expands using z=m²+S+EA:
 N_H=N₀(η)−W∇ηJ_m−(W²−S)η/6,
 N₀=aΠ_H|D_spη|²−Π_Hη³/18−mΠ_Hη²/6+(EA/6)η,
 J_m=mA/6+C/18.
Set R₀=N₀·∇g, L₁=∇ηJ_m·∇g, L₂=η·∇g/6. Then N_H·∇g=R₀−W L₁−(W²−S)L₂. On the true good domain where A and ∫η⁴ are bounded, |L₁|,|L₂|≤C by deterministic derivative bounds, and original paid radial tails allow polynomial-growth cutoff errors negligible relative S (S≥c/V). If standardized fourth moment E W⁴=O(S²) in this candidate, ||(W²−S)L₂||₂=O(S) plus negligible tail. Also ||W L₁||₂≤C√S, so replacing PW by W in the pairing with W L₁ costs o(S) by §1. Therefore
 **liminf [Re E((PW)* P R₀)−E(W² L₁)]/S ≥ d.**
It is important that W² weights the *actual* L₁, not E L₁ times S by assumption. The term R₀ depends only on nonzero modes (and fixed actual m,EA), a concrete degree up to five hidden polynomial with explicit Fourier weights. L₁ is the lower-degree response coefficient. 
This is a stricter physical target on a conventional shrinking candidate: if the actual old-prefix response Re E(PW P R₀)=o(S) and the signed E W² L₁≥−o(S), the long-window restoring theorem would exclude it. Conversely one of these two weighted terms must pay a positive fraction of S. Neither sign has been certified in the actual negative-mass family. No new Gaussian assumptions or new experiments. A family with P(v_q) growing or V S² failing is not covered by this narrower reduction.

## Why this target is useful
A true ordered proof can now attack a *known polynomial* and its actual low-frequency, mode-coupled covariance rather than a generic full stationary density derivative of millions of coordinates. The independent current-power branch remains necessary; one cannot infer its upper bound from this calculation. Original ξ and first-shell physical clock remain independent; Gate D OPEN.
