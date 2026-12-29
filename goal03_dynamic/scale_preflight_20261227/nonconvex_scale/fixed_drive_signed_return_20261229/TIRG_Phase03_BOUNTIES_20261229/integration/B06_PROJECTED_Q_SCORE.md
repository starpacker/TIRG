# Exact conditional projection of the active q-score: remove zero-mode slow component

From B06_THERMAL_ACTIVE_FEEDBACK.md, the true normalized relative negative score R_q=f_q/V-U_q solves L*R_q=v·∇U_q, and B0 has correction -V E Cov(F,R_q|q). This note removes the part of R_q in the zero-mode slow direction **exactly**, and gives a forward-Poisson representation of the remaining correction. It is useful if the genuine fast/conditional gain estimates can be transferred to this static conditional subspace. It is not a proved full critical gap.

Use true conditional projection Pi_q=E[·|q], Q=I-Pi_q in L²(rho), F_c=QF, R_c=Q R_q, bar G(q)=E[G|q] for gradient power G=∫|D eta|² (not a Poisson test). Denote the true uniform active amplitude a and actual stationary forward/reverse generators as before.

The marginal current is zero, so the actual marginal score f_m/V=-b_eff(q). Also b_eff(q)=-Pi_q U_q + a bar G(q). Consequently

**Pi_q R_q = f_m/V - Pi_q U_q = -a bar G(q).**              (1)

No inversion or field estimate: the large conditional mean of this relative score is known exactly in terms of actual conditional gradient power. It is not approximated by zero. Now project the true equation L*R_q=v·∇U_q:

Q L* Q R_c = Q(v·∇U_q) - Q L*(-a bar G(q))
           = Q(v·∇U_q) + a bar G'(q) Q b_q*.               (2)

The q-only diffusion derivative term disappears under Q. Since Q b_q*=F_c-2 v_q (original marginal current E[v_q|q]=0), an equivalent signed source is

Q L* Q R_c =
 Q[v·(∇U_q - 2a bar G'(q) e_q)] + a bar G'(q) F_c.        (3)

This new source contains explicit actual gradient-power response, not an arbitrary shift of the zero coordinate. Derivatives here are actual conditional gradient-power derivatives; use weak q testing/regularization if not in the operator domain. No assumption bar G' small. At passive a=0,v=0 the source vanishes as required.

## Forward conditional Poisson pairing for the true B0 score correction

The score correction in the exact B0 formula is -V<E F_c R_c> (actual L² rho pairing). If one finds a mean-zero conditional test u with Q u=u and

Q L Q u = F_c,

then exactly

E[F_c R_c] = E[u (v·∇U_q + a bar G' Q b_q*)].                (4)

This follows by taking the adjoint of the projected true physical generator on the conditional subspace and (2); it is a weak pairing identity. Thus the nonlinear hidden-score feedback can be paid without explicitly approximating the stationary log-density derivative, using a forward physical conditional Poisson response and true current/source. If a trial u has residual e=F_c-Q L Q u, keep E[e R_c] exactly. For a Hodge split of v its first term is E[∇u·M∇U_q] plus actual current residual, with the physical scaling M_phys=V^-1 M_eng. The second contains the actual conditional gradient-power response and real forward/reverse hidden force difference. Neither is silently removed.

## Precisely what coercivity would be sufficient

For Q u=u, dissipativity of the true generator on invariant law gives

Re <u,-Q L Q u>=V^-1 E|∇u|².

If a true conditional Poincare inequality E Var(u|q)<=C/V E|∇_eta u|² holds uniformly (actual stationary conditional distribution, all complement modes included), this projected generator is coercive with inverse norm at most C on the appropriate closed form domain. That is a sufficient route to bounding u/R_c without paying the uniform zero-mode slow pole. This is strictly not inferred from total radial concentration or thin outer shell contraction; all nonzero modes still include potential slow sectors. A nested version can project out low modes first and retain their signed Schur feedback, using B01/B02 actual thin-shell results only within their matched domain. A complete proof must establish a genuine projected inverse or an explicit trial with residual, rather than infer it from fixed finite R ellipticity.

This separates the unknown q-slow susceptibility from the specific conditional score response in B0. It is compatible with a large conditional thermal variance term in B0 and a possible J² feedback; no smallness presumed. Actual negative-mass recovery cancellation and the true critical family remain OPEN; no new physical data, confirmation, or parameter changes.
