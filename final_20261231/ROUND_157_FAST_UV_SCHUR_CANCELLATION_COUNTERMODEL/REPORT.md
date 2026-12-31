# R157 — Why high-mode forgetting, fresh high thermal uncertainty and positive bare low restoration do not decide the shifted critical point

31 December 2026. Exact **logical countermodel**, not the original M1 and not additional experiment. The purpose is to prevent a mistaken Gate D PASS after the actual R150–156 advances. It identifies which conclusion is still needed. This is not a counterexample to the original M1 physics, nor a spatial critical universality claim.

## 1. A solvable shifted slow coordinate with many genuinely fast hidden coordinates

Let V→∞, noise coefficient D=1/V, m>0 fixed. One scalar q and N_H=floor(n_H V) real hidden coordinates z (take N_H odd or choose an even orthogonal complement) have extensive-coordinate potential

    H(q,z)=(q−m)^4/4 + (λ/2)||z−c q||²,

where λ>0 and ||c||=c0>0 are fixed, independent of V. Use all-even stationary diffusion

    dq=−∂_q H dt+√(2/V) dW_q,
    dz=[−∂_z H+g J_H ∂_z H]dt+√(2/V) dW_H.

Here J_H is a constant skew matrix, J_H c=0, a rotation on the orthogonal high complement with trace J_H^T J_H=Θ(N_H); take fixed nonzero g if extensive dissipation is desired. The Gibbs law exp(−V H) is invariant because the skew field J_H∂_z H has zero divergence and zero work along ∇H. Its invariant density factorizes in q and y=z−cq.

## 2. The true high block has all the qualitative properties that have been established for the original deep M1

For prescribed identical q paths and shared high Brownian driver, z differences obey

    Δ zdot=−λ(I−gJ_H) Δz,

so ||Δz_t||=e^(−λ t)||Δz_0||. Even the global high path forgets its initialization with a uniform physical rate. The mean low drift arising from remote high initials decays at the same rate. High block resolvent is uniformly analytic Re z>−λ at the tangent level, and the orthogonal high component is a genuine fast rotational OU process.

Given the full initial state and the entire exact low q path over duration h>0, the high orthogonal components are still independent of subsequent q observations because q only uses the c-parallel high combination and the independent low/c-parallel drivers. Each orthogonal high coordinate has conditional variance $(1-e^{−2λ h})/(Vλ)$ from fresh Brownian noise. Summing gives conditional high innovation ≥((N_H−1)/V)(1-e^(−2λh))/λ→positive constant. If g≠0 there is also extensive EPR

    dot S = V E||gλ J_H(z−cq)||²
          = g² λ tr(J_H^T J_H) = Θ(V).

The low **instantaneous direct Jacobian** at fixed z is uniformly restoring:

    ∂_q b_q = −3(q−m)²−λ c0² ≤−λ c0²<0.

These facts are compatible with the following exact slow critical behavior.

## 3. Yet the true shifted marginal is critical in its collective coordinate

Integrating the Gaussian high coordinates gives the exact stationary marginal

    ρ_q(q) ∝ exp[−V(q−m)^4/4].

Consequently E q=m>0, Var(q)=V^−1/2 v_4, with

    v_4=2 Γ(3/4)/Γ(1/4)>0.

The centered collective susceptibility V Var(q)=v_4 sqrt(V) diverges. In particular positive average shift does not prevent this softening.

The q/c-parallel sector is a reversible two-coordinate gradient diffusion. Its spectral gap is Θ(V^−1/2): the upper bound follows by testing centered q in the Rayleigh quotient, D/Var(q)=V^−1/2/v_4. For the lower bound change coordinates from (q,c·z/c0) to (q,(c·z/c0)−c0 q). The stationary density is a product of a scaled quartic scalar and an independent Gaussian. The quartic exp(−u^4/4) probability on the real line has a finite Poincaré constant (e.g. the elementary one-dimensional tail criterion: tail probability times accumulated inverse density is bounded at finite x by continuity and at large x by quartic exponential asymptotics); scaling q−m by V^-1/4 therefore gives C_P=O(V^-1/2). The Gaussian's Poincaré constant is O(V^-1). The transformed physical diffusion metric has fixed positive minimum eigenvalue depending only on c0, so the Rayleigh quotient gives gap ≥c V^-1/2. Remaining orthogonal rotations do not alter the reversible q/c-parallel sector and have uniform gap. Thus the collective time clock is genuinely slow in this countermodel, not just a finite-volume covariance bump.

There is no claim of a spatial correlation length: this is a collective-coordinate countermodel designed to test the logical sufficiency of the original proof ingredients.

## 4. Exact causal cancellation of the low restoring rate

The true q and c-parallel high tangent satisfy, along the actual stochastic q path,

    δqdot=−[3(q−m)²+λc0²]δq + λ c0 δz_∥,
    δzdot_∥=−λ δz_∥+λ c0 δq.

Eliminate δz_∥ as in R151. The high-induced memory kernel is the deterministic positive function

    K(t−s)=λ² c0² e^(−λ(t−s)),
    ∫_0^∞ K(u)du=λ c0².

The high response is analytic near zero frequency, yet its integral cancels **exactly** the direct restoring term λc0². The residual critical low restoring coefficient is 3(q−m)², which tends to zero in the stationary scaling. Hence a fast UV kernel can create a critical *static* Schur cancellation without itself carrying a critical clock or suppressing fresh high noise.

This is exactly why an original M1 high memory gap and mean-field bias, or an unadapted/direct low restoring coefficient, are insufficient to decide the original deep shifted criticality. R153's lower form and R156's state-adaptive localized-weight issue still must be settled on the real M1, by a strict uniform positive effective low restoring form or an actual critical construction. Our countermodel deliberately changes the equations; it neither proves nor refutes that such cancellation happens in M1. Gate D remains INCONCLUSIVE / NOT PASSED.
