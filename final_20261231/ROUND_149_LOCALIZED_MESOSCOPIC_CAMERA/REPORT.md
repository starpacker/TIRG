# R149 — Spatial coarse-graining itself erases the arrow: localized mesoscopic cameras at the original M1 physical clock

31 December 2026. Strengthens R148 beyond global Fourier-mode cameras. Work with the original zero-field interacting M1, true explicit noncritical mass window 0≤β≤1/800, original sharp sphere and stationary noise, R≥10^6. All observables below are mathematical measurement choices within that stated model; no change of dynamics, acquisition, or access to sealed confirmation sets. Original deep shifted criticality remains unproved/unexcluded and Gate D unpassed.

## 1. Effective Fourier participation replaces number of allowed modes

Let φ be a deterministic real source in the retained spherical Fourier space, with uniformly bounded Haar L² norm. Express it in the normalized complex Fourier basis e_k as φ=Σ c_k e_k (conjugate coefficients give real φ). Define

    b(φ)=max(1,(Σ |c_k|)^2).

For each scalar readout source F(X)=<φ,X>, the actual semigroup gradient u_t=∂P_t F is linear in φ. The true common metric gives a deterministic global norm bound ||u_t||≤C exp(βt). For a single normalized complex Fourier source, its pointwise second moment is constant over space by translation covariance and bounded by C exp(2βt). Applying Minkowski in probability to the Fourier expansion of u_t therefore yields

    sup_y E|u_t(y)|² ≤ C b(φ) exp(2βt).

The global E∫|u_t|²≤C exp(2βt) then gives

    ∫ [E|u_t(y)|²]² dy ≤ C b(φ) exp(4βt).

This is the only joint-source modification needed in the true R136/WHITE Hessian fourth-trace proof. For clarity, its time dependence can be checked explicitly rather than allowing the Gronwall coefficient to grow with t:

Write W=∂²P_tF, A=G^(1/2) W G^(1/2), Z=D E tr A⁴ and B=D² E Σ_i tr A²(∂_i A)², with physical D=1/V and the same fixed common metric as the original proof. The point-value Poincaré/reproducing-vector bound yields

    E∫|u_t|⁴ ≤ C[b(φ) exp(Ct)+Z].

The cubic and active terms in the true Hessian equation, by the original weighted field-moment and trace Cauchy bounds, have absolute contribution at most

    C (Z+B)^(1/2) [Z(b(φ) exp(Ct)+Z)]^(1/4).

Here C is fixed because the field weighted-moment, reproducing-vector and stationary LS constants are uniform; all time dependence from the first-gradient deterministic bound entered the **source** b(φ) exp(Ct). Let S=b(φ) exp(Ct). For the part involving √Z use weighted AM-GM Z^(3/4)(S+Z)^(1/4)≤Z+S. For √B use Young:

    C √B[Z(S+Z)]^(1/4) ≤ ε B + C_ε √[Z(S+Z)] ≤ ε B + C_ε(Z+S).

Thus after absorbing fixed ε into the dissipative negative B term, Z'≤C Z+C b(φ)exp(Ct), with Z(0)=0. This proves

    D E tr W⁴ ≤ C b(φ) exp(Ct),

and in particular confirms single-exponential dependence on the remote time L (rather than a possible incorrect double-exponential Gronwall constant). This is exactly the sharpened R138 trace argument without a support cardinality restriction. It uses the original sharp projection only in L² and reproducers; no L⁴ multiplier bound for the sharp sphere.

For any individual camera rows φ_i, let b_R=max_i b(φ_i), δ_eff=b_R/V. Pair bracket density concentration in R148 uses only the two participating source fourth traces and uniform first gradients. Therefore its bound holds with δ_eff in place of m_R/V:

    Var(dot Q_ij(t)) ≤ C exp(CL) δ_eff^(1/2).

All R148 multivariate smoothed TV and KL arguments follow unchanged with δ_eff, provided the spatial row operator is uniformly bounded for the true directional tail. There is no need for a union of support modes to be small. Even individual normalized high-wave Fourier modes (b=O(1)) thus obey an actual volume-decay bound if the spatial rows are fixed across frames; the proof of covariance reversibility uses spatial symmetries at every k. This is a statement about nonlocal normalized Fourier measurements, not local full-resolution cameras.

## 2. Localized spatial cameras with mesoscopic averaging length

Take a nonzero real ψ∈C_c^∞(R³) supported in a unit ball, and a physical averaging radius ℓ_R with ℓ_R→∞ and ℓ_R/R→0. For a center y_0 on the 2πR periodic spatial torus, define the periodically interpreted normalized bump

    f_(ℓ,y0)(y) = (2πR/ℓ)^(3/2) ψ((y−y0)/ℓ)/||ψ||_(L²(R³)).

Its Haar L² norm is exactly 1 when the support fits in one torus lift, for which ℓ/R≪1 suffices. Its complex Fourier coefficient for k=n/R, n∈Z³, using \hat ψ(q)=∫e^(−iq·z)ψ(z) dz, is

    c_k = (ℓ/(2πR))^(3/2) e^(−ik·y0) \hat ψ(ℓ k)/||ψ||₂.

All placement dependence is a harmless phase. For any M>3 there is C_M with |\hat ψ(q)|≤C_M(1+|q|)^−M, by integration by parts. With s=ℓ/R≤1, shell counting or unit cubes gives

    Σ_(n∈Z³) (1+s|n|)^−M ≤ C_M s^−3.

For example split the region into shells j≤s|n|<j+1 and use cumulative balls: each shell can be bounded by C s^−3(j+1)^2 after comparison with cubes (or dyadic shells). Hence

    Σ_k |c_k| ≤ C (R/ℓ)^(3/2).

The squared norm of frequencies exceeding the original physical cutoff |k|>1 is at most C_M ℓ^(3−2M) for ℓ≥1, by the same Fourier decay and lattice-shell estimate. Projecting the bump onto the *actual retained sharp sphere* P_R does not increase its coefficient l1 or norm. Its norm tends to 1 uniformly for the stated ℓ/R; divide by ||P_R f||≥1/2 at sufficiently large ℓ if a unit row is desired. Therefore for the actual normalized measured functional supported on the original physical space,

    b(φ)/V ≤ C ℓ^−3.

No substitute smooth cutoff was made. A local average of X with a smooth window acts identically on the bandlimited physical field whether or not the test itself is written as P_R f.

For each camera row use its calibrated Gaussian noise at a fixed fraction of the passive-reference standard deviation. The passive covariance diagonal Fourier lower bound from R135 is uniform ≥c/V for every retained normalized mode, hence also for every unit row by quadratic summation. The passive upper is not needed for the normalized row norm bound. Thus removing the √V normalization after whitening changes each row by a bounded gain. For one such row of course the spatial operator norm is bounded. For many positions select spatial bumps whose supports are disjoint before P_R, hence they are orthonormal in Haar L². The projected row family has operator norm ≤1 before individual normalizations, because P_R is orthogonal and the unprojected rows are orthonormal; normalizing by lower bound 1/2 and passive whitening adds bounded factors. Arbitrary simultaneous overlapping gains are not covered unless the explicit operator bound holds.

These are real localized coarse measurements on different regions of the same interacting field, not independent latent domains. The observation geometry is fixed over frames so the actual lag covariance is symmetric by scalar translation and inversion.

## 3. True movie KL bound in physical coarse-graining length

Apply R148 with δ_eff≤C ℓ^−3 to a fixed count n of correctly matched physical frames, independent Gaussian readout at each frame, same rows. There are constants a,C>0 such that

    TV(P_R,G_R)≤C d_R ℓ_R^(−3a),

and when the TV bound is sufficiently small,

    I_C(R,ℓ_R)≤ C d_R ℓ_R^(−3a)[d_R+1+log ℓ_R].

In particular there are positive c,η, independent of R in the explicit noncritical mass window, such that for d_R≤c ℓ_R^(3a/4), true KL is ≤C ℓ_R^(−3a/2) up to enlarging a constant for finite ℓ (the proof can use η=3a/2). For fixed d the sharper logarithmically corrected ℓ^−3a bound also follows. A small enough polynomial number of disjoint mesoscopic local averages can therefore be observed at identical true clock/noise while the arrow still vanishes. The number selected must of course not exceed the geometrically available O((R/ℓ)^3) disjoint centers; this still allows a polynomially growing actual family for suitable ℓ_R=R^b, 0<b<1. For instance take any positive exponent below both 3ab/4 and 3(1−b) for the sensor count as a power of R. The bound is independent of how their centers are arranged under this geometric operator bound.

Compared to increasing volume at fixed global Fourier modes, this is a direct physical coarse-graining-scale result: even spatially localized sensors lose the hidden arrow when their *averaging length* grows. It is not a claim of information disappearance at fixed microscopic spatial resolution. In the same actual model the full EPR rate remains Θ(V). At a fixed nonzero physical duration, independent movie detection needs at least Ω(ℓ_R^(3a/2)) movies for a fixed classification error under the stated polynomial camera budget. This is a lower bound, not an achievable cost or critical slowing-down exponent.

## Boundaries

The scalar covariance time symmetry is a consequence of true translation and inversion invariance, not of a presupposed Gaussian field. The multivariate Gaussian-smoothed comparison uses actual nonlinear transition martingales and the certified noncritical LS. The contrasting genuine interacting rotational M2 Gaussianized low-mode movie can retain a nonzero arrow (R145). No result here settles deeper fixed negative-mass shifted criticality, singular EPR after subtraction, or the two originally targeted critical detection exponents; no formal Gate D/E/F PASS is implied.
