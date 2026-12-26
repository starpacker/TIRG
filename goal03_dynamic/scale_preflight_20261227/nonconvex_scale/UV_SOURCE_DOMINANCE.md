# The induced uniform source is UV dominated under fixed physical cutoff scaling

Continuation of ACTIVE_SOURCE_FISHER_THEOREM. All statements here apply to actual stationary continuous finite Galerkin law, external source 0, |r'|/R²≤1/4, then R→∞.

For any subset S of retained real Fourier directions, same integration by parts and Cauchy give
    G_S=E Σ_{i∈S} K_i X_i² ≥ (Σ_{i∈S} sqrt(K_i))²/J,
where J is entire actual stationary Fisher trace. Thus for any fixed 0≤α<1, S={αR<|n|≤R},
    liminf R^-3 G_S ≥ 2.80907131 (1−α^4)².
For α=1/2, liminf G_high/R³≥2.46891 (exact coefficient below). Active source high-shell lower scales as R^(5/2). This is a true UV-shell bound, not a Gaussian equipartition approximation.
On the other hand for any fixed M (independent of R), all fixed camera modes and any fixed number of low Fourier shells,
    G_{|n|≤M} ≤9M² E||X||²=O(R).
Thus their share of G=Θ(R³) is O(R^-2), and their active uniform-source contribution at most O(R^1/2) versus total Θ(R^5/2). The physical active source term is dominated by progressively eliminated modes when low wavevector indices and physical UV are fixed. A similar shell lower holds for any α, though the bound naturally weakens as α→1.

This pins down an actual UV source operator in the zero-mode equation independent of any mean-field closure or approximate simulator. It does **not** prove the whole renormalized uniform field equals gG: the cubic high-mode skew and the mass term can cancel it. In fact for X=z+q, with z the zero mode and q mean-free,
    E[B_0|z]=−r z−u z³/6−(u z/2) E[||q||²|z]−(u/6) E[∫q³|z]+g E[G_q|z].
Critical-manifold calibration must assess the complete conditional effective force, including cubic high-mode skew. Introducing an external conjugate field counterterm to cancel the complete effective source would be a new physical path; no such alteration is made here. The theorem is about static sign asymmetry/UV contribution, not camera time-reversal KL and not an exponent. It explains why h_ext=0 matching alone is insufficient to assume the RG path is on the intended disordered critical manifold.

## Negative sign-mixture anchor feasibility test

Seed593 common-noise stationary OU reference (with actual model q) plus physical active ±g antithetic trapezoid simulations, n20 h=.004 burn2/sample2. In original observation noise metric for five frames, squared norm even shift from anchor median .95768, mean 1.25644; contrast squared norm median5.41298, mean7.58333 (95th percentile20.2583, max72.0336). These are nowhere near the small shifts needed for an A physics upper of order 1e-8. Also not certified true invariant. **Simple Gaussian anchor fails the feasibility screen**; do not spend further compute on this reference. Keep exact general sign-mixture theorem, but a much better conditional physical coupling or actual signed residual is necessary. This negative establishes no physical upper or no-go of every possible coupling.
