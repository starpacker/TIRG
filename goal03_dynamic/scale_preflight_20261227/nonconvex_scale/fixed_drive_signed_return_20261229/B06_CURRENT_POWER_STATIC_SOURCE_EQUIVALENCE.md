# B06 — actual hidden source power reduces to one signed static cross and one physical current resolvent
2026-12-30 Shanghai. Independent rederivation using the verified [round5 long-window restoring theorem](https://github.com/starpacker/TIRG/blob/a27605f168881a6725614e34f54bdbd9035225f5/reports/TIRG_BOUNTY_D-B06_worker/round5/power/AUDIT_DEEP_ZH.md), corroborating the collaborator's later R6 reduction. Original fixed physical drive, zero field, no new samples. No assumed mixing or spectral gap.

Use physical time s=9t_phys, V=R³, W=q−m, S=EW², χ=VS, dW=[−δ(KW)+δH_m]ds+√(2/V)dB. Round5 proves 1+V P(H_m)≍χ on −.234≤τ≤0, with a fixed T>0 and d>0 such that P(T⁻¹∫₀ᵀ K≤d)≤V⁻⁸; also ||KW||₂≤C√S, S≥c/V, true radial high moment/tail conditions from that proof. In particular these are actual statements with no presumed global contraction. For any stationary real process X, P(X)=∫(1+ω²)⁻¹ dν_X(ω) with its actual centered two-sided time spectral measure.

## 1. Independent derivation of static + variogram criterion
Let C_H=Cov(q,H_m). Exact stationary variance equation gives C_H=E[K W²]−1/V. Define D_T=T⁻¹∫₀ᵀ E[(q(t)−q(0))²]dt. Then
 E[K W²]=E[W(0)² T⁻¹∫₀ᵀ K(t)dt]+E[T⁻¹∫₀ᵀ K(t)(W(t)²−W(0)²)dt].
On the true radial good region of the collaborator proof |K| is bounded; Cauchy bounds absolute second term by C√(S D_T) plus O(V⁻²) from the paid high-moment/tail exception (choose polynomial tail exponent large enough). Indeed ||W(t)+W(0)||₂≤2√S. The first term is at least d S−O(V⁻²) by the long-window lower-tail probability V⁻⁸, uniform fourth moments and uniform lower K≥τ. Thus C_H≥d S−C√(S D_T)−C/V. Young absorbs half of d S. Conversely [C_H]_+≤C S by ||KW||₂≤C√S, and D_T≤4S. Therefore
 **χ≍1+V[C_H]_++V D_T.**
This is a signed cross, not the absolute covariance or total source variance. It follows directly from pinned round5, without needing a separate unverified numerical result. Constants depend on the fixed T and mass window, not R.

## 2. Replace D_T exactly up to the martingale floor by current spectral power
Let j=v_q actual zero-coordinate stationary velocity. For any t≥0, true forward/backward Itô decompositions give q_t−q₀=∫₀ᵗ j(X_r)dr+(M_t−M_rev,t)/2, each martingale has variance 2t/V (no independence). Define A_T=T⁻¹∫₀ᵀ E[(∫₀ᵗ j dr)²]dt. In joint path×uniform-time L², triangle and reverse triangle yield
 **|√D_T−√A_T|≤√(T/V).**
The actual mean of j is zero from stationarity. Fourier spectral integration gives
 A_T=∫2[1−sin(Tω)/(Tω)]/ω² dν_j(ω), continuous kernel value T²/3 at ω=0.
For fixed T, this kernel is uniformly comparable to (1+ω²)⁻¹. Explicit lower multiplier min(19T²/60,2(1−sin1)) follows from alternating Taylor bound for |Tω|≤1 and sinc≤sin1 for |Tω|≥1; upper T²/3+4 follows from each of K≤T²/3 and ω²K≤4. Hence
 **1+V D_T≍_T 1+V P(j)**.
There is no need to assume that the hidden velocity has short correlations or is white noise. Combining with §1 and round5:
 **1+V P(H_m)≍1+V[C_H]_++V P(j)** on the actual reported mass window.
To prove no susceptibility divergence in that window it is enough to jointly pay the signed static cross C_H≤C/V and single direction P(j)≤C/V. Conversely if the family is genuinely slow, the signed cross must be large (as in previous mixed-cumulant ledger); if fast despite χ divergence, the dynamic part must have anomalous current power. The two debts are physically distinct.

## 3. Form-norm upper route, no global gap assumption
Actual generator L=−S_op+A_op, S_op nonnegative symmetric with Dirichlet E|∇f|²/V. Real stationary resolvent identity gives P(j)=⟨j,(1−L)⁻¹j⟩≤⟨j,(1+S_op)⁻¹j⟩. Thus it suffices to certify the actual weak-form bound |E jf|≤C V⁻¹/²(E f²+E|∇f|²/V)¹/². The conditional q-mean of j is exactly zero by scalar marginal zero flux. If a true weak hidden flux T satisfies j=−μ_q⁻¹ divη(μ_q T) at fixed q with E|T|²≤C/V², the above norm follows by hidden integration by parts. No global hidden-space spectral gap needed. Pure q drift cancels explicitly:
 j=(aG−C/18−qA/6)−E[aG−C/18−qA/6|q]−V⁻¹∂q log μ_q.
Do not bound these signed three terms separately without checking scale.

Alternatively if there is an actual conditional Poincare rate κ(q) for the hidden symmetric conditional form on a controlled region, use κ=0 elsewhere. Because E[j|q]=0, test only f_c=f−E[f|q], so E f²+E|∇f|²/V≥E[(1+κ(q)) f_c²]. Conditional weighted Cauchy gives the squared dual bound
 P(j)≤E[j²/(1+κ(q))].
Uniform conditional gap is not established, and raw j² may be large. The weak-flux criterion is the more direction-specific target. This can be paid with actual high-shell conditional estimates only if the shared old-prefix current is also controlled; a single thin shell does not settle it.

## Conclusion
Clearer than an independent H_m high-order spectral bound: decide the true signed static cross, and one real probability current's frequency power (actual symmetric form upper sufficient). Finite-box R3 P(H_m)<.000577 does not transfer to negative-mass family. No new data, no Gate D PASS.
