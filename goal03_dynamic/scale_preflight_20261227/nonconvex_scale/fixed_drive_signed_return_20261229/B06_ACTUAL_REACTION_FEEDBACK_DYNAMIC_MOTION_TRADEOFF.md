# Actual static–dynamic tradeoff: unresolved reaction feedback forces a zero-mode motion floor
2026-12-30 original M1, fixed physical drive, zero external field. This combines the exact hidden-source cancellation with restoration to obtain a quantitative physical necessary condition on a slow critical candidate, without assuming the current bound. No new physical data.

Let S=Var q, U_R=Var(E[R|q]), R the exact polynomial residual of 4db8978 (all reaction and projected terms), T_f=Var(f−Lf). By f9fbef5 the actual uniform T_f≤C holds and
$$
 C_H\le\sqrt{S U_R}+\sqrt{P(j)T_f}.
$$
The fixed-m actual restoring window gives the signed static source lower (974a00d, from actual long-window K_m> d and the true q variogram):
$$
 C_H\ge dS-C\sqrt{S D_T(q)}-O(V^{-1}).
$$
Here T is its fixed physical window; d>0 and constants independent of R. The actual current/variogram equivalence gives P(j)≤C_T(D_T(q)+V^-1). The same proof only uses original actual moments; S≤C. Thus, with constants enlarged,
$$
 d S\le\sqrt{S U_R}+C_T\sqrt{D_T(q)+V^{-1}}.
$$
Rearrange to the actual tradeoff
$$
 \boxed{\ D_T(q)+V^{-1}\ \ge\ c_T S^2\left(d-\sqrt{U_R/S}\right)_+^2.\ }
$$
This does not assume D_T=o(S), χ divergence, bounded standardized fourth, or any Gaussian conditional approximation. The result holds wherever the actual K_m window and the uniform polynomial generator moment bound both hold; conservatively use the proved overlapping window −.222≤τ≤0. The square is finite and nonnegative for S>0, guaranteed by the finite-volume diffusion. The O(V^-1) static fee is absorbed into √(D_T+V^-1).

## Physical alternatives
- If U_R≤d² S/4, then D_T(q)+V^-1≥c S². Thus the actual conditional reaction mean being too weak requires a compensating, measurable dynamical zero-mode motion floor; for VS²→∞ the microscopic 1/V term cannot supply it.
- Conversely if VS²→∞ and D_T(q)=o(S²), then liminf U_R/S≥d². A genuinely slow candidate has no escape through an amplified but purely fast mixed current. The regenerated reaction source itself must retain the leading conditional q dependence after the exact gradient-source removal.
- As an explicitly conditional exponent statement, suppose S∼R^-p with 0<p<3/2 and the actual fixed-physical-window normalized zero-mode variogram is O(R^-z). If U_R=o(S), the inequality forces z≤p, because D_T/S≥cS asymptotically. Therefore any slower fixed-window motion exponent z>p requires U_R/S bounded away from zero. This uses the **actual normalized fixed-window variogram** and is NOT an identification of a relaxation-time exponent without its corresponding dynamical scaling law. It makes the obstruction to critical slowing precise instead of treating any large χ as sufficient.

This is a tradeoff between two still-unpaid actual quantities, not an affirmative finding of either branch. It is stricter than the earlier covariance-only test: it identifies when dynamic feedback is quantitatively too fast to replace the static reaction feedback. No claim of an actual critical point, information exponent or Gate D PASS. Pinned upstream: 974a00d5657749ea82280967ef84a613ca8df5ed, 4db8978a53213c874ef06daedc6ba775ffb843be, f9fbef590fa1950b9355f92a9e70215a33e39ac8.
