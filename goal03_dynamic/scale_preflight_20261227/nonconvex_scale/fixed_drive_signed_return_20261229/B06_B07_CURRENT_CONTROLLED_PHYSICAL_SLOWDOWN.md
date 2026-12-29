# B06/B07 — actual nonreversible zero-mode susceptibility and physical slowdown
2026-12-29. Original fixed drive and zero field. Analytic result; no acquisitions. Complements B06_CONDITIONAL_HODGE_CURRENT_AND_FROZEN_RESPONSE.md. This is an integrated *physical time* criterion, not a five-frame KL or Gate D certificate.

## 1. Nonreversible resolvent bound
Use normalized field ψ=X/√R, actual fast time s=R²t_eng=9t_phys, D=1/V, full smooth stationary μ. On L²(μ) write L=−S_op+A_op, with S_op the nonnegative symmetric generator and A_op=v·∇ skew-adjoint. Dirichlet form of S_op is D E|∇f|². Let W=q−Eq, S=E W². Then
 (W,S_op W)=D,   A_op W=v_q,   E[v_q|q]=0.
For z>0 take K=z+S_op and define the actual damped inverse norm
 M(z)=(v_q,K⁻¹v_q).
In finite-R domain with the usual stationary cutoff/form limits, the symmetric part of (K−A_op)⁻¹ is (K+A_op^* K⁻¹ A_op)⁻¹. Equivalently the quadratic form can be represented by
 (W,(z−L)⁻¹W)=sup_f {2(W,f)−(f,K f)−(A_op f,K⁻¹ A_op f)}.
One can alternatively obtain just the needed lower bound by testing the resolvent's symmetric/antisymmetric equations, avoiding a claim of global boundedness of A_op. Restrict to f=cW and optimize c:
 **∫₀∞ e^(−zs) E[W_s W_0]/S ds ≥ S/(z S+D+M(z)).**
This quantity is the actual forward stationary correlation with no Gaussian or reversible replacement. The inequality concerns a Laplace integral of the signed correlation, not monotone decay or a single-exponential time constant. For z>0 it is well-defined even if the zero-frequency inverse diverges.

If VS→∞ and V M(1/(VS))=O(1), then with z=1/(VS) the normalized Laplace correlation grows at least order VS. Since s=9t_phys, the factor relating this to physical time is fixed independent of R. Thus susceptibility divergence plus this one directional bound enforces genuine critical slowing in the zero-mode integrated sense. If the actual integrated correlation at that z stays bounded despite VS→∞, necessarily M(z)≳S (subtract zS+D=2/V). The antisymmetric current must carry an actual inverse-energy debt of susceptibility order or larger. Neither static susceptibility alone nor the bare recovery Λ is enough.

## 2. Exact connection to the actual conditional Hodge decomposition
Let (0,s_H) be the hidden solenoidal field relative to actual μ_q, and w=v−a(0,s_H) as in B06_CONDITIONAL_HODGE_CURRENT_AND_FROZEN_RESPONSE.md. Both v and (0,s_H) are divergence-free relative to full μ. For every suitable f,
 (v_q,f)=−E[W w·∇f].
Indeed apply stationarity to ∇(Wf), and the hidden solenoidal part drops because W is q-measurable. Therefore, from the variational dual definition of K⁻¹,
 M(z)≤ V E[W²|w|²].
This is a weighted residual-field bound; it has no full circulation norm. It can still be too large near criticality. If typical W²~S and E|w|²~1/V, this coarse estimate is O(S), not O(1/V). The weighted current alone should not be used as a claimed proof of slowing.

A sharper target is purely in the hidden sector. If there is an actual conditional flux T(q,η) such that
 v_q=−μ_q⁻¹ divη(μ_q T),
 then (v_q,f)=E[T·∇η f] and M(z)≤V E|T|², uniformly z>0.
In particular solve the genuine conditional symmetric Poisson equation
 S_H(q) χ=v_q,  S_H=−D μ_q⁻¹ divη(μ_q∇η), with conditional centering.
Then T=D∇ηχ, and
 **M(z) ≤ E[(v_q,S_H(q)⁻¹ v_q)_{μ_q}].**
Here the right side is the actual hidden-direction inverse norm, not its frozen invariant analogue. The equality for its energy follows from conditional integration by parts; existence can be interpreted by a dual closure or positive-resolvent limit. A uniform negative-mass conditional gap of the *entire hidden space* is not required. It suffices that this *particular source* costs O(1/V) in the inverse norm. This is precisely where a direction-specific hidden-shell / low-charge proof can connect B06 to the physical B07 clock: no assumption R=ξ.

An alternative for q-only scalar tests f(q) is to optimize the full variational formula using A_op f=f′v_q; the conditional flux T allows the bound (A_op f,K⁻¹ A_op f)≤V E[(f′)²|T|²]. Thus a conditional bound is a genuine estimate of the symmetric inverse cost for all q test functions, not an asserted scalar Markov dynamics.

## 3. Proof audit in a two-coordinate soluble example
Take b_q=−2q+η, b_H=−3η, diffusion D. True covariance S=8D/15. From the prior audit v_q=(−q+8η)/13=(8/13)(η−q/8). True conditional Var(η|q)=13D/40, so its conditional symmetric gap is D/(13D/40)=40/13, and conditional S_H acts on η−q/8 by 40/13. Its inverse energy for v_q is (13/40)*(8D/65)=D/25. Hence the bound at z→0 is τ_int≥(8D/15)/(D+D/25)=20/39. The actual τ_int from covariance propagation equals [S/2 + Cov(q,η)/6]/S=25/48; indeed 25/48>20/39. This is merely an algebraic test of sign, metric and normalization, not actual M1 evidence.

## Acceptance and handoff
For original negative mass, prove/deny VS divergence via B06 true force recovery and separately pay the source-specific inverse norm for v_q on the actual μ_q, particularly the old low history. If the norm is O(V⁻¹) then ordinary physical zero-mode integrated slowing follows automatically. If it is larger, prove the signed resolvent or locate an actual fast mechanism; no inference from divergence of sharp-UV ξ alone. The zero-mode result would not by itself establish xi exponent, observer-specific lag, Jp dominance, or nonzero θ. Gate D stays OPEN.
