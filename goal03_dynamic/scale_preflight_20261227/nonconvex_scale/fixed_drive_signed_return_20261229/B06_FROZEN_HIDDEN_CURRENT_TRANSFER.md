# B06 — exact stationary current transfer from frozen hidden dynamics
2026-12-29. Analytic work on original zero-field, fixed physical driving M1 only. No trajectories, no confirmation, no change of detector or protocol. **Conditional reduction, not Gate D PASS.**

## 1. Actual versus frozen hidden law
Use physical coordinates q=spatial mean, hidden η=ψ−q, V=R³, D=1/V, orthonormal Fourier coordinates with the same noise metric. Write b_q=−τq−q³/18+O(q,η), O=aG−J, G=∫|D_spatial η|², J=q∫η²/6+∫η³/18. Write L_H(q) for the exact frozen-q hidden backward generator; ρ(q,η)=m(q) μ_q(η) for the *actual* full stationary density. v_q=b_q−D∂_q logρ. Integration over η gives E[v_q|q]=0 by vanishing boundary current.

If the frozen hidden generator has an invariant ν_q, solve its centered Poisson equation
 L_H(q) u(q,η)=O(q,η)−ν_q O(q,·).
Existence/regularity and integrability of u must be independently established on the mass window. No identification μ_q=ν_q is implied. The equation applies to any O, not just the force. All identities below require the indicated integrations by parts or a limit with cutoffs and controlled boundary terms.

In stationary full dynamics L_H(q)^†ρ=∂_q(ρ v_q). Testing at fixed q with u gives the exact identity
 m(q)(μ_q O−ν_q O) = ∂_q[m(q) E(u v_q|q)]− m(q) E(u_q v_q|q).
It follows for every test f(q) that
 **E[f(q)(O−ν_q O)] = −E[v_q(f' u + f u_q)].**
The q derivative is at fixed η. This formula does not depend on the gauge u→u+c(q): both gauge terms vanish by E[v_q|q]=0. It includes the cross-history / hidden-current correction neglected by replacing the actual conditional law with the frozen invariant law. It eliminates direct differentiation of the actual density in the error term except inside the true q current.

With c-subscripts denoting actual conditional centering and W=q−Eq, S=EW²,
 |Cov(q,O−ν_q O)| ≤ ||v_q||₂ ||u_c+W(u_q)_c||₂. 
The stronger weighted form is useful if the true current is localized. No conditional gap of ν_q alone is enough: the norms are taken in actual μ, not ν_q.

## 2. Negative mass: two separate obligations
Define b_fr(q)=−τq−q³/18+ν_q O, a frozen-hidden effective drift, not an imposed closure. Exact stationary moment gives E[W b_q]=−D. Substitution of the transfer identity produces
 D=−E[W b_fr(q)]+E[v_q(u+W u_q)].
If the actual distribution's two-point support has b_fr one-sided slope ≤−δ<0 (or merely −Cov(q,b_fr)≥δS), then
 δ S ≤ D+||v_q||₂ ||u_c+W(u_q)_c||₂.
Hence under a uniform positive δ and actual centered current/corrector product O(1/V), VS=O(1): conventional susceptibility divergence is excluded. If VS diverges, frozen restoring drift cannot stay uniformly strong unless the exact correction rises to δS−D. This gives a threshold, not a sign assertion. The important unknown in negative τ is the actual frozen hidden force response: the raw cubic coefficient 1/18 alone does not imply δ>0.

For example, sufficient estimates would be V E v_q²=O(1), V E u_c²=O(1), V E W²(u_q)_c²=O(1); these require real conditional mixed bounds near negative mass and are not yet established. If only a fixed-window bound is available, the out-of-window signed covariance must be paid separately. Shrinking support or a movable shell is not proof of full hidden response.

## 3. Cubic consistency at a continuous critical point
Let P3=W³−αW²−βW−γ be the actual monic orthogonal cubic (orthogonal to 1,W,W²), M3=E P3²>0. Apply the same identity with f=P3:
 |E P3(O−ν_q O)| ≤ ||v_q||₂ ||P3' u_c+P3(u_q)_c||₂.
If P3 coefficients have critical moment scaling and the actual conditional second moments of both u_c and (u_q)_c are uniformly O(V⁻¹) in q (or the corresponding weighted bounds hold), and ||v_q||₂=O(V⁻¹/²), this error is O(S/V), assuming S bounded, E(P3')²=O(S²), M3=O(S³). Divide by M3≳S³: the error is O(1/(VS²)), vanishing only if VS²→∞. Thus the previous necessary cubic feedback coefficient 1/18 can be transferred to ν_q under explicit, quantified genuine-current estimates. At a first-order mixture or an anomalously shaped distribution those moment assumptions must be checked, not assumed.

## 4. Exact two-coordinate sign audit (not physical M1)
To check the boundary/current sign, take b_q=−2q+η, b_η=−3η and diffusion D. Stationary Gaussian covariance is Eη²=D/3, Eqη=D/15, Eq²=8D/15. Frozen η mean is 0 but true E[η|q]=q/8; for O=η, u=−η/3. E[v_q η]=E[b_qη]=D/5 (the density-gradient contribution is 0 by integration by parts). Then −E[v_q u]=D/15=E[q(O−ν_q O)]. In particular the transfer correction need not vanish even when the frozen hidden generator is completely independent of q. This is a sign/normalization audit, not evidence of actual M1 criticality.

## Handoff
B06 tasks: (i) quantify b_fr' or its actual signed covariance over negative mass using the full interacting frozen generator, not a Gaussian closure; (ii) prove an actual conditional q-current/corrector product bound, perhaps via the relative score equation and weighted mixing across low shells. The needed bound is the centered, direction-specific product above, not a global entropy or total Fisher bound. A proof of divergence must still separately establish actual physical slow relaxation and remove sharp-UV cusp artifacts. Fixed-drive GATE D, original five-frame h=.004 and cross-scale Jp dominance remain open.
