# B06/B07 — extra positive quadratic feedback and a direct physical slowdown dichotomy
2026-12-29. Original fixed-drive continuous M1, zero field, unchanged cutoff. No acquisition. Uses actual positive mean certificate 31b1ebb050524828e51e8dad3a737f27da8cc102, previous cubic B06 requirement and the collaborator's cross-history transfer. These are necessary/sufficient conditional criteria; not a proof of actual criticality.

## 1. A continuous critical endpoint at positive mean needs an additional quadratic hidden response
Write W=q−m, S=E W², m=Eq, D₀=1/V, b_q=B−λ q−q³/18+F, with λ=τ+EA/6, F=a(G−EG)−q(A−EA)/6−C/18. The means and coefficients are those of the actual one-arm stationary law. Form its monic orthogonal quadratic
 P₂=W²−α W−S, α=EW³/S, M₂=E P₂²>0.
It is orthogonal to 1,W. For any smooth polynomial p(q), stationarity of its antiderivative gives E[p(q)b_q]=−D₀ E p′(q) (no hidden q drift closure). In particular E P₂′=−α and
 **E[P₂ F]/M₂ = m/6 + E[P₂ W³]/(18 M₂) + α/(V M₂).**
Here E[P₂W²]=M₂ exactly, so the first term comes from 3mW² in q³. No sign of third moment has been assumed.

If S→0, standardized moments through order 6 bounded, and M₂≥c S², then α=O(√S), |E P₂ W³|≤sqrt(M₂ E W⁶)=O(S^(5/2)), and the two remainders are O(√S)+O(1/(V S^(3/2))). Consequently when V S^(3/2)→∞,
 **E[P₂ F]/M₂−m/6→0.**
On the fixed positive-drive mass window τ∈[−.103,1], the new actual positive-mean result makes the liminf strictly positive (uniform conservative >.001/6). At τ∈[−.1,−.075], >.025/6. Thus a candidate continuous critical point at nonzero m needs a genuine *quadratic* hidden feedback in addition to the linear restoring cancellation and bare cubic cancellation. A simple linear renormalized mass closure cannot produce this endpoint if it leaves the quadratic coefficient uncompensated.

For reference let P₃ be the monic orthogonal cubic in W, M₃=E P₃², P₃=W³−α₃ W²−β₃ W−γ. Orthogonal recurrence yields
 W P₂=P₃+δ₂ P₂+(M₂/S)W,
 δ₂=E[W P₂²]/M₂.
Then E P₂ W³=(α+δ₂)M₂, so the preceding exact identity can also be written m/6+(α+δ₂)/18+α/(VM₂). This presents the same condition entirely through measurable actual moments.

Moreover with κ_j(Y)=E[P_j Y]/M_j, P₁=W, M₁=S,
 κ₂(F)=a κ₂(G)−(m+δ₂)κ₂(A)/6−(M₃/M₂)κ₃(A)/6−κ₁(A)/6−κ₂(C)/18.
The M₃ ratio or κ₃(A) may be singular near criticality and must not be discarded without proof. The formula separates which true hidden responses must make the positive quadratic term. Previous root result κ₃(F)=1/18−(3S−β₃)/(VM₃) remains valid separately. For n≥4 monic actual P_n orthogonal to degree≤3, exact E P_n F=−D₀ E P_n′, so even higher hidden projections are restricted; useful only with the associated moment scale.

## 2. Transfer the condition to the actual old low history
Use the collaborator's actual coarse prefix G_hist and fine history conditional concentration, a_T=V^(-1/2) times e^(C₀T) up to fixed constants. Let overbar=conditional expectation on G_hist. On the original contracting-shell conditions and radial moment envelopes, ||q−qbar||_p, ||F−Fbar||_p≤C a_T for each fixed p, up to superpolynomial errors. Under the standardized shape assumptions above,
 ||P₂−P₂bar||₂≤||P₂(W)−P₂(Wbar)||₂≤C√S a_T
 by factorization and fourth-moment Hölder, since Wbar has fourth moment no larger than W. Conditional expectation is L²-best. The exact residual covariance gives
 |E P₂ F−E[P₂bar Fbar]|≤C√S a_T².
Divide by M₂≥cS². Taking T=ζ log(V S^(3/2))/(2 C₀), 0<ζ<1, makes this relative error vanish, while the collaborator's fast-window assumptions remain in their required logarithmic domain. Thus
 **E[P₂bar Fbar]/M₂−m/6→0**
 on that candidate scale. This more specifically requires an *old-prefix* positive quadratic feedback; the new shell/fresh noise fluctuations cannot pay it. It does not approximate P₂bar by P₂(Wbar) in the pairing.

## 3. New direct physical-time criterion, weaker than the inverse-energy upper
Let q_s denote the actual stationary forward process at fast time s=9t_phys. For finite s≥0, on the same path use forward and reversed stationary semimartingale decompositions (reverse drift b*=b−2v). They give
 q_s−q_0=∫₀ˢ b_q(X_t)dt+M⁺_s,
 q_0−q_s=∫₀ˢ b_q^*(X_t)dt+M⁻_s,
 with quadratic-mean martingale norms ||M⁺_s||₂=||M⁻_s||₂=√(2D₀s). The second is a martingale in reversed filtration; no independence is assumed. Subtraction yields the exact stationary forward-backward decomposition
 q_s−q_0=∫₀ˢ v_q(X_t)dt+(M⁺_s−M⁻_s)/2.
By stationarity and triangle inequality,
 **1−Corr(q_s,q_0) ≤ [s sqrt(E v_q²)+sqrt(2s/V)]²/(2S).**
If VS→∞ and E v_q²=o(S), this forces diverging physical zero-mode relaxation in the ordinary correlation sense: for every fixed s, normalized correlation tends to one; indeed the bound tends to zero uniformly for s=o(min{sqrt(S/E v_q²),VS}) (with infinite convention when v_q=0). If E v_q²=O(1/V), correlations remain near one for s=o(√(VS)), and time to a fixed correlation loss is Ω(√(VS)). This is weaker in rate than the previous resolvent result when its inverse-norm condition is satisfied, but requires only one actual L² current bound, not the full inverse norm. It does not assume that autocorrelation is monotone or nonnegative at all times.

Conversely if a sequence with VS→∞ loses a fixed amount δ>0 of normalized correlation at a bounded s>0, the same inequality implies liminf E v_q²/S≥2δ/s² (for s allowed to vary in (0,s_max], use s_max). This is stronger than just a nonzero current. By E v_q²=E b_q²+I_q/V²−2Λ/V and uniform Fisher/recovery envelopes, the correction is O(1/V). Also E b_q²=E Var(F|q)+I_m/V² with I_m≤I_q=O(V). Therefore on such a sequence
 liminf E Var(F|q)/S≥2δ/s².
If true susceptibility diverges but actual physical q relaxation stays fast, its conditional hidden force must have anomalous fluctuations of at least order S, not order 1/V. On a movable outer shell under collaborator concentration, the decomposition
 E Var(F|q)=E Var(F|L_P)+E Var(E[F|L_P]|q)
 has first term O(w/(RV))=o(S), since VS→∞ and w/R bounded. The whole anomalous force variance must then reside in the true shared low-history conditional mean, not in a fresh thin high shell. This is an explicit alternative to settle with B02/B06, using real physical time not engineering R normalization.

## 4. Scope
The quadratic projection is genuinely needed for a regular shrinking critical cloud about a nonzero mean. The forward-backward estimate gives a direction-specific criterion for slowing without proving the true critical point. Neither proves the shape conditions, actual susceptibility divergence, finite-drive camera information, or the signs of J² competitors. No new physical observations, no modified detector, confirmation sealed. Gate D OPEN.
