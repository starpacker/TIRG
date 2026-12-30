# Actual hidden-source conditional-tail separation test (D-B06)
2026-12-30. Original continuous M1, zero external field, fixed drive, −.234≤τ≤0. Uses the actual stationary measure; no new trajectories, no confirmation access. This strengthens the scalar signed covariance criterion into independently testable conditional source contrasts: a genuinely slow divergent susceptibility cannot hide behind cancellation between positive and negative magnetization tails. It is not a proof of criticality or of its absence.

## 1. Exact one-dimensional stationary identity
Use W=q−m, S=EW², V=R³, H=H_m, K as in R5 worker and the actual source equivalence report. The true zero-mode drift is b_q=−δ(KW)+δH, diffusion 1/V. For any bounded Lipschitz f(Z), Z=W/√S, stationarity applied to an antiderivative (linear growth, justified by smooth truncation and uniform actual moments) gives
[
 E[H f(Z)] = E[KW f(Z)] + (EH-EKW) E f(Z) - (V\sqrt S)^{-1}E f'(Z).
]
For any nonnegative nonzero gate f, let p_f=E f and H_f=E[H f]/p_f, W_f=E[W f]/p_f. The constant EH−EKW is common to all gates, so subtracting two conditional means eliminates it exactly. This identity does NOT replace the hidden conditional law by a Gibbs conditional law.

## 2. Actual long-time restoration gives nonlinear conditional contrasts
Choose the fixed T supplied by the R5/deep worker long-window result (arbitrary polynomial tail): P(\bar K_T<d)≤V^{-p}, e.g. d=.0002 in the deepest authorized mass window. Let D_T=T^{-1}∫_0^T E|W(t)−W(0)|²dt and M_K=(EK²)^{1/2}, uniformly bounded by the actual radial moment ledger. For f:[−∞,∞]→[0,1] with Lipschitz derivative envelope L=ess sup |f'|, assume C_f=ess sup |f+zf'| finite. Then g(w)=w f(w/√S) is C_f-Lipschitz. Stationarity and Cauchy give the exact finite-window estimate
[
 |E[KW f(Z)]-E[\bar K_T W(0) f(Z(0))]| ≤ C_f M_K\sqrt{D_T}.
]
If f_+ supported on Z≥r_+>0, g_+≥0. Since K≥τ, on the exceptional event the loss is bounded using E g_+²≤S:
[
 E[KW f_+(Z)]≥ d E[W f_+(Z)] - C_{f_+}M_K\sqrt{D_T}-(d+.234)\sqrt S V^{-p/2}.
]
For f_- supported on Z≤−r_-<0 the reverse inequality holds (g_-≤0), with the same absolute fee. Thus the true conditional contrast satisfies
[
 \frac{H_{f_+}-H_{f_-}}{\sqrt S}
 ≥ d(r_++r_-)
 - M_K \sqrt{D_T/S}(C_{f_+}/p_+ + C_{f_-}/p_-)
 - (d+.234)V^{-p/2}(1/p_+ +1/p_-)
 - \chi^{-1}(L_+/p_+ + L_-/p_-).
]
This is a signed, nonlinear multi-gate consequence, not just the single covariance E[WH]. All terms are actual original-M1 observables or inherited rigorous constants. It applies at any finite R for which the inherited tail bound holds; no asymptotic manipulation inside a conditional path measure.

## 3. Two nonvanishing gates exist under a standard bounded-shape hypothesis
If along a candidate sequence E Z⁴≤M<∞, then Hölder gives E|Z|≥M^{-1/2}; EZ_+=EZ_-≥1/(2√M). With c=1/(4√M), Cauchy gives P(Z≥c),P(Z≤−c)≥1/(16M). Use fixed piecewise-linear ramps f_+=0 on z≤c/2, 1 on z≥c, f_-(z)=f_+(−z). Each p≥1/(16M), r=c/2, L=2/c, C_f≤3. Weak derivatives suffice; equivalently smooth arbitrarily close ramps. Therefore under χ→∞ and D_T=o(S),
[
 \liminf (H_{f_+}-H_{f_-})/\sqrt S ≥ d/(4\sqrt M)>0.
]
Even without a bounded standardized fourth, the preceding theorem holds for any two specified gates with probabilities bounded below. The shape hypothesis is NOT inferred from the unconditional fourth moment.

## 4. Use in the next actual-source audit
The earlier equivalence 1+V P(H)≍1+V[C_H]_++V P(j) means two routes must be addressed. If the actual current bound P(j)=O(1/V) is established, then D_T=O(1/V) and the tail contrast inequality becomes an independent necessary signature of χ→∞. More quantitatively, if for these fixed gates the actual normalized contrast is ≤(1/2)d(r_++r_-) and the tail probabilities are lower bounded, rearranging the displayed finite-R inequality bounds χ uniformly when D_T≤C/V. This excludes critical growth without estimating the entire H spectrum. The implication is conditional on the actual current bound and finite-R statistical/certified contrast, not fulfilled by synthetic controls or a passive reference.

Test the source signature with existing *negative-mass actual* static receipts only, if their raw q,H values exist; record both contrast and p separately. Do not choose gates by observed favorable H, and do not buy more samples without approval. No such certified negative-mass contrast or current bound is established here. The original zero-field critical/gate conclusion remains OPEN. This identifies a short static side task complementary to the dynamic current certificate; it does not require repeating five-frame KL engineering.

Upstream: a27605f168881a6725614e34f54bdbd9035225f5 (actual R5/deep time-average restoration), 974a00d5657749ea82280967ef84a613ca8df5ed (current-power equivalence).
