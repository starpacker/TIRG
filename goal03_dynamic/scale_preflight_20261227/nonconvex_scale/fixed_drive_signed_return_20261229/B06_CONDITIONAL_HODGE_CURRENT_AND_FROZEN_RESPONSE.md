# B06 — directional conditional Hodge bound and actual frozen-response split
2026-12-29. Original M1, zero field, fixed physical drive. Analytic derivation; no new acquisition. Follow-up to B06_FROZEN_HIDDEN_CURRENT_TRANSFER.md (ed22b22481d7b19bc23daa7a893f17c0ab6b7a3a). **No uniform negative-mass estimate yet.**

## 1. Eliminate the extensive hidden circulating current exactly
Use original physical coordinates q,η and diffusion D=1/V. Drift b=−∇U+a B, with B=(G,B_H), G=∫|∇η|² and B_H independent of q by shift invariance of the active term. Let ρ=m(q)μ_q(η) be the actual stationary law and v=b−D∇logρ. Assume integrations by parts and L² weighted gradient closure (or smooth cutoff limits with a paid tail). v is the orthogonal divergence-free part of a B in L²(ρ), since v−aB=−∇(U+Dlogρ), and E v·∇f=0. Also E(v_q|q)=0.

For each q, decompose the hidden vector using **actual** μ_q:
 B_H=∇η φ(q,η)+s(q,η),   divη(μ_q s)=0.
This is the weighted Helmholtz problem in hidden coordinates, equivalently
 E_{μ_q}[∇η φ·∇η f]=E_{μ_q}[B_H·∇η f].
A q-dependent constant gauge is free. Require a differentiable choice in q with needed integrability; the approximate version below can be used without assuming differentiability of the exact projection. The field (0,s) is divergence-free under the full ρ even though s is q dependent. Thus
 aB=a∇φ+a(0,s)+a(G−∂qφ,0).
Let c denote actual conditional centering in q. Subtract the q-only gradient of a ∫ E(G−∂qφ|q)dq to replace G−∂qφ by K_c. The exact full Hodge projection gives
 v=a(0,s)+w,  w=P_sol[a(K_c,0)], K_c=(G−∂qφ)_c.
Consequently
 **E v_q² + E|v_H−a s|² = a E[v_q K_c]**, 
 and **||v_q||₂ ≤ |a| ||(G−∂qφ)_c||₂**.
This is a directional, actual-law replacement for an extensive bound on the *total* stationary current. No conditional hidden solenoidal field contributes directly to this bound; its q-dependent gradient response does. The stronger exact square identity can retain the nonnegative w_H term.

For arbitrary differentiable trial φ, decompose B_H−∇ηφ=s+r_H using actual hidden projection. If exact φ is difficult, contraction yields
 ||v_q||₂ ≤ |a| sqrt( E[(G−∂qφ)_c²]+E|r_H|² ).
Indeed subtract a(0,s) and the full and q-only gradient fields. The residual gradient norm equals the conditional variational dual norm of f→E[(B_H−∇ηφ)·∇ηf|q], so an actual weighted residual certificate can be used rather than solving φ exactly. Lebesgue-divergence-free B_H is NOT necessarily solenoidal under μ_q.

Differentiating the weak exact projection at fixed η and q-independent hidden test f gives
 E_{μ_q}[∇η φ_q·∇η f] = E_{μ_q}[(∂q log μ_q)s·∇η f].
Here ∂q B_H=0; otherwise its derivative must be added. By hidden weighted orthogonality the forcing involves only the true solenoidal part times the conditional q score. That is the remaining cross-history derivative; it cannot be discarded or bounded by a product of unconditional means. Conditional Poincaré would give Var(φ_q|q)≤C_H(q)E[|(∂q log μ_q)s|²|q], but this can be very loose near criticality. The actual conditional q score is ∂q log μ_q=V[(b_q−E(b_q|q))−v_q]. Its evaluation cannot substitute a frozen or passive law.

In particular, if E Var(G−φ_q|q)=O(V⁻¹) in the *actual* model (or the analogous trial residual certificate holds), then V E v_q²=O(1), exactly the first hypothesis of the previous frozen-response transfer. This condition is sharper than controlling the extensive total hidden drive. Combined with actual centered frozen Poisson corrector estimates it makes the transfer error O(V⁻¹); it does not independently prove that those estimates hold.

## 2. Derivative of the full interacting frozen-hidden force
Let ν_q be invariant for the exact frozen L_H(q); this is distinct from actual μ_q. Define J=q∫η²/6+∫η³/18, O=aG−J, A=∫η², and u solving L_H(q)u=O−ν_q O. Assume regular differentiability in q and validity of Poisson identities. Since ∂q b_H=−∇η J (the active drift is shift invariant) and O_q=−A/6, differentiated invariant equation gives
 (ν_q O)' = −ν_q A/6 + ν_q[∇η J·∇η u].
No q derivative of the Poisson solution is needed in this formula; the derivative of the stationary law is accounted for by its generator. If v_fr=b_H−D∇ηlogν_q is the frozen hidden stationary current, stationarity and integration by parts produce
 ν_q[∇η J·∇η u] = −V Cov_{ν_q}(J,O)−V ν_q[(u−ν_q u) v_fr·∇η J].
Therefore with b_fr=−τq−q³/18+ν_q O,
 **−b_fr'(q) = τ+q²/6+ν_q A/6 − V Var_{ν_q}(J) + aV Cov_{ν_q}(G,J) + V ν_q[(u−ν_q u)v_fr·∇ηJ].**
This is an exact frozen hidden Schur-response decomposition. The last term is an irreducible nonreversible response; even perfectly known frozen static covariance alone does not determine sign. In the passive limit it vanishes, recovering the usual constrained free-energy curvature. The negative-mass obstruction can now be separated into (a) signed frozen thermal-active covariance and (b) directional frozen-current transport, then (c) true q-current transfer above. It is not permissible to apply a passive density comparator to the actual active frozen current without a certificate.

For a frozen law with symmetric Dirichlet gap λ_H>0 (D E|∇f|²≥λ_H Var f), the Poisson energy identity gives D E|∇u|²=−E[u(O−ν_q O)]≤Var O/λ_H. Hence |ν_q ∇J·∇u|≤sqrt(V Var O/λ_H) sqrt(ν_q |∇J|²). This may serve as a conservative sign certificate at high mass. It usually loses critical scale as λ_H→0 and need not be used when the signed formula is sharper.

## 3. Independent algebra sign audit
For the two-coordinate OU audit b_q=−2q+η, b_H=−3η, D=1/V, a=1, B=(η,0), U=q²+3η²/2, exact φ=s=0. Cov(q,η)=D/15, Var(q)=8D/15, Var(η)=D/3. Hence v_q=(−q+8η)/13, v_H=(−5q+η)/13, E v_q²=8D/65, E v_H²=D/13. Sum is D/5=E[v_qη]. Conditional Var(G|q)=13D/40, yielding the predicted directional bound. This verifies normalization and positive-square sign only; not an actual nonlinear M1 estimate.

## Acceptance debt
To resolve original M1 negative mass, certify response on the actual mass window, not just existence of uniform high-mass shells. Need a signed lower restoring bound or a genuine cancellation with divergent long-wavelength susceptibility and physical relaxation. For current transfer the precise new debt is Var(G−φ_q|q) and the two centered Poisson corrector norms; for frozen curvature it is the signed covariances and v_fr transport term. No claim that the actual noisy five-frame KL, critical exponent, or Gate D is established.
