# B06 supplementary exact cubic feedback requirement for a critical zero-mode fluctuation

This assists the appointed B06 worker's current question: can original zero-external-field, fixed physical drive M1 actually support divergent correlation length? It extends the worker's equations (6) in af4825a276b2c36bd67735ffb626cfead43b0048 (SCALE_ZH.md) by a third-order conditional response and a marginal score form. It neither assumes a critical family nor proves that xi is finite. No new physical samples or change of model.

Use the same physical scaled coordinates V=R³, noise sqrt(2/V), zero mode q, true positive fixed-drive stationary arm. The exact low drift is

b_0=B - lambda q - q³/18 + F,

where B=a EG, lambda=tau+EA/6, F actual nonzero-mode feedback (worker's notation). m=Eq, W=q-m, S=E W²>0. Keep the full actual F. It is not a passive equilibrium conditional approximation.

## 1. Exact cubic orthogonal projection

Let P_3=W³-alpha W²-beta W-gamma be the monic degree-three polynomial orthogonal to 1,W,W² under the **true** stationary zero-mode law. Finite box smooth positive marginal and confining moments ensure this polynomial exists uniquely; denote M_3=E P_3²>0. Its coefficient beta has units S.

Since stationarity gives E[P_3 b_0]=-(1/V) E[P_3'] and the bare B,lambda q, and terms of q³ below degree 3 are annihilated, we get exactly

E[P_3 F] = M_3/18 - (3S-beta)/V.                         (1)

Hence the actual conditional hidden feedback cubic coefficient after all constant, linear and quadratic regressions is

R_3 := E[P_3 F]/M_3 = 1/18 - (3S-beta)/(V M_3).            (2)

The sign of the finite-box diffusion correction is not fixed, and cannot be dropped in a finite estimate. For a Gaussian zero-mode law P_3=W³-3SW, beta=3S and that correction is exactly zero; no Gaussian approximation is assumed.

For a family with standardized centered moments of Z=W/sqrt(S) through order six uniformly bounded, and standardized degree-three residual moment E[(Z³-Proj_{<=2}Z³)²]>=c>0 plus a uniformly nondegenerate Gram matrix of 1,Z,Z², Gram-Schmidt coefficients in Z are bounded. Thus beta=O(S) and M_3>=c S³. If independently VS²→∞, (2) forces

R_3 → 1/18.

For example the conventional critical variance S∼R^{-1-eta_stat+o(1)} with eta_stat<1/2 satisfies VS²→∞, but this scaling and standardized distribution nondegeneracy are not given by the original model. More generally replace them by the directly testable moment conditions beta=O(S), M_3≳S³, VS²→∞.

The result is independent of the sign of m, the mean compensation Fbar and the linear/quadratic feedback R_1,R_2. Those cannot compensate the cubic test. In particular, if actual conditional feedback E[F|q] is only quadratic in q (or its cubic orthogonal projection is o(M_3)) then such a critical fluctuation regime is impossible. Quantitatively

|| E[F|q] - Proj_{<=2}E[F|q] ||_2 >= |1/18 - (3S-beta)/(V M_3)| sqrt(M_3),

so reproducing an order S^{3/2} nonquadratic feedback is necessary. This isolates one real hidden conditional response the original active M1 must generate, rather than just a global positive mean force. It is a necessary condition, not yet an obstruction proved for actual F.

For any higher monic orthogonal P_j (j>=4), the bare cubic and lower drift vanish against P_j; exactly E[P_j F]=-(1/V)E[P_j']. Thus all higher hidden projections are tied to the marginal diffusion contribution. These identities do not require the original sign posterior or the noisy movie.

## 2. Exact whole conditional force identity

Let rho_0(q) be the true stationary zero-mode marginal. Stationary marginal current on the real line vanishes: integrate the full stationary equation over other coordinates, then use integrability and tails to set the one-dimensional constant current to zero. Hence

B-lambda q-q³/18+ E[F|q] = (1/V) partial_q log rho_0(q).

Writing the true standardized marginal f_Z(z), this is the exact feedback identity

E[F|q] = -B+lambda q+q³/18 + (1/(V sqrt(S))) partial_z log f_Z(Z).   (3)

If actual standardized Fisher J_Z=E[(partial_z log f_Z)²] exists and sqrt(J_Z)/(VS²)→0, then

|| E[F|q] - (-B+lambda q+q³/18) ||₂ / S^{3/2}
     = sqrt(J_Z)/(VS²) →0.

That is the entire conditional hidden-force polynomial cancellation on the zero-mode fluctuation scale. The original full absolute Fisher bound does not imply standardized Fisher is bounded uniformly; this is an independent condition, not a conclusion. Equation (1) is weaker but only needs actual polynomial moments, which may be easier to audit.

## Relation to the actual correlation-length question

These conclusions concern the true zero-mode susceptibility VS and distribution, not simply the second-moment length. Original xi²=(L/2π)²(S/S_1-1). A divergence of xi can in principle occur with bounded VS if the first shell has different scale or the nonlinear effective mass difference is sufficiently large. Retain the worker's independent Delta/r form; do not deduce critical S from xi alone or R from xi. The useful check is: under any hypothesized diverging-xi conventional critical family, independently establish S, S_1, Gram shape, and test the actual P_3 F projection in the original zero-field fixed-drive law. If it lacks the required cubic feedback, that specific family is excluded; if it satisfies it, hidden feedback must be included in physical critical tuning. No new acquisition or modified threshold, no Gate D pass.
