# First gate: the coupled high-band conservative return leaves a strict restoring margin; exact active dressing row

2026-12-30. Original continuous, zero-field, fixed-drive M1. All coefficients below are evaluated along the actual full active stationary process. No physical integration, new data, clamped Gibbs law, weak-drive expansion, or changed external field. For the weighted regular slow critical candidate described in 272f6906, this controls the **joint conservative comparison across an entire high-band union**, irrespective of its internal conservative off-diagonal couplings. The full active return and the actual low-history regression remain unclosed.

## 1. One jointly responding block, not a sum of thin shells

Use physical K=-Delta, a=.18 sqrt(3), and H the entire retained real Fourier subspace at radii >= beta, beta>sqrt(.234/9). All other histories and high noise are held in the prescribed-history tangent experiment. Let f be the bounded normalized slow q modulation of 272f6906, E f²=1. On any finite time interval [0,T], put

    C=9 K_H+tau I, D_C(t)=C+P_H M_{psi(t)^2} P_H/6,
    A_a(t)v=2a P_H(Dpsi(t) dot Dv),
    B=f P_H psi²/6, D_a=2a f P_H K psi.

D_C is positive definite with modulus 9 beta²+tau, in every actual background. Let T_C be the retarded inverse of partial_t+D_C, zero initial value; T_C* is its advanced adjoint, zero terminal value. Write w_C=-T_C B. This comparison changes only the tangent operator, not the sampled background or physical model. Let w be the true joint same-complement tangent on this finite interval:

    (partial_t+D_C)w=-B+A_a w,    w(0)=0.

All averages below use actual expectation and normalized uniform time average. Equations hold first pathwise with localization; use averaged formulas whenever the displayed moments are finite. No joint active stability or eternal tangent is assumed.

Let Lambda=E[f²(tau+integral psi²/6)]. Define B_C=<B,T_C B> and actual direct return B_dir=<-B+D_a,w>. For w_C, the exact dissipative energy identity including the nonnegative terminal fee d_T=E||w_C(T)||²/(2T) gives

    B_C = <w_C,D_C w_C> + d_T,
    Lambda-B_C = tau + <w_C,C w_C> + E_time integral psi²(f+w_C)²/6 + d_T.

Thus all conservative cross-shell interactions inside H are already included jointly. No triangle sum over shells occurs.

## 2. Actual weighted energy lower bound and rational certificate

For each actual field, Z=integral psi², u=P_H psi², U=<u,C^-1 u>. Cauchy against psi gives

    ||psi(f+w)||² >= (f Z + <u,w>)²/Z.

The zero Z case is read by continuity. Minimize over w in the C energy (a scalar quadratic Schur optimization), obtaining for every w

    <w,C w> + ||psi(f+w)||²/6 >= f² Z²/(6Z+U).

This estimate uses the entire high-block inverse without any shell diagonal approximation. Weighted Cauchy and stationarity, with z=E f² Z, Q=E f² integral psi⁴, Y=Q-z², give

    Lambda-B_C >= tau+ z²/(6z+E f² U)
                >= tau+ z²/(6z+Y/(9 beta²+tau)).

Here U<=||P_H psi²||²/(9 beta²+tau) and E f²||P_H psi²||²<=Y by the excluded zero mode and Jensen. It holds for either sign of the candidate mean. On the explicit regular slow limiting slices, 272f6906 and 76dc6c supply actual uniform z,Q,G, Lambda and directional score floors; f² is the weight, not an independent sampling measure.

conservative.py (with exact arithmetic signed.py from 582595b) covers z at width 1/40 and negative tau at width 1/200 for tau in [-.234,0], Lambda>=.095. Use Q<8.125², G>=.353, G<=.526, |m|<=1.775, m²+J<=z; repeated directional score floor and the common radial residual inequality of 76dc6c, dropping the favorable 4 c m²J term. Every accepted rectangle uses downward z and upward Y, and mass at its most negative end. 7400 rectangles; exact margins are recorded in CONSERVATIVE.json. The confirmed strict lower bounds are

| jointly retained high-band radius beta | lower bound on Lambda-B_C |
|---|---:|
| .55 | .00864 |
| .60 | .01971 |
| .65 | .02880 |
| .70 | .03632 |
| .80 | .04791 |

The outer .55 cutoff retains about 83.36% of the asymptotic 3D ball by mode count. The .50 and lower-cutoff estimates do not exclude zero; these negative results are retained. The bounds are eventual regular-slice liminf bounds, not claims about finite R4/R5 or actual total criticality.

## 3. Exact nonperturbative residual for simultaneous active feedback

Unlike the sum of individual active returns, the resolvent algebra in this joint block is exact without perturbative expansion:

    w-w_C=T_C A_a w,
    B_dir=B_C+<D_a-A_a* T_C*B,w>.

Let w_*=T_C*B (the actual-background conservative advanced tangent). Spatial integration by parts within the original Galerkin space yields the exact full active dressing identity

    A_a* w_*=-2a P_H div(w_* Dpsi),
    D_a-A_a*w_*=-2a P_H div((f-w_*)Dpsi),
    B_dir-B_C=2a < (f-w_*)Dpsi, Dw >.

Thus simultaneous conservative cross-shell returns can be controlled by the unconditional positive curvature certificate above; **all** remaining direct active modification of that comparison (including its repeated interactions with the conservative block) is a single actual signed work term. If this entire prescribed-history high band is to cancel Lambda, its actual active work must at least exceed the corresponding strict conservative margin (e.g. >.01971 for beta=.60). This is a nonperturbative necessary condition, not an upper bound on that work. The fully actual conditional feedback can additionally include the low-band/history response; no identification of B_dir and B0 is made.

For a single individually contracted near-eigenshell a sharper independent total-return upper also follows immediately without separately paying the conservative and active norms. In the notation F=f x, Z=f r, alpha=m/3, gamma=2a beta²-m/3, S=alpha F+Z/6, ignore the explicitly separately bounded thin width term. B_dir=<-(gamma/alpha)S+(alpha+gamma)Z/(6alpha),T_H S>. For positive alpha,gamma, the time energy <S,T_H S>>=kappa_H ||T_H S||² gives
    B_dir <= (alpha+gamma)^2 ||Z||²/(144 alpha gamma kappa_H)+width
by a single square completion. This removes the extra 1/(36 kappa_H) term in the earlier split bound; it does not add cross-shell responses as independent.

## 4. Scientific status

This is a rigorous nonlocal conservative comparison and reduction of the active coupled tangent debt, not a proof of original full contraction or a critical no-go. The signed work above must be controlled along the actual responding tangent, not using a surrogate ensemble or assuming the response is stable. The remaining complement histories and bulk conditional feedback are also essential. Gate D OPEN. No new integrations, no confirmation access, no collaborator task.
