# R155 — Matched localized coarse-graining: true interacting rotational infrared movie Gaussianizes but retains its arrow

31 December 2026. Extends R145 from volume-global Fourier rows to actual spatially localized averages of a growing physical radius, to match the R149 M1 coarse-graining result. M2 is the positive-mass nearest-neighbor O(2) interacting lattice at fixed spacing, with r,u,Γ,T>0, κ>0, and 0<|g|≤Γ, as in R144–145. No additional physical acquisition, original deep critical claim or formal Phase04/05 confirmation. This is an independently defined noncritical comparison, not the same critical fixed point as M1.

## 1. Uniform pointwise fourth-moment coupling: no volume-dependent remote initialization

Recall the true extensive energy H and dynamics

    dφ = (−Γ I+gJ)∇H dt + √(2ΓT)dW,
    J(φ1,φ2)=(−φ2,φ1).

For two actual same-noise trajectories, δ_i is their vector difference at site i. R145 established L² pathwise global contraction using on-site quartic monotonicity and exact skew cancellation of the Laplacian. Here a stronger fact is useful:

    ∑_i |δ_i(t)|⁴ ≤ exp(−4Γr(t−s)) ∑_i |δ_i(s)|⁴.

To prove it, differentiate ∑|δ_i|⁴/4. The on-site nonlinear drift is Euclidean dissipative for |g|≤Γ by R145; multiplying its local pairing by |δ_i|² keeps the sign. The mass term yields −Γr∑|δ_i|⁴. For each spatial bond set x=δ_i, y=δ_j, v=x−y and F(z)=|z|² z. Its contribution is

    −κΓ (F(x)−F(y))·v + κg (F(x)−F(y))·Jv.

Along the segment z=y+t v, DF(z)=|z|² I+2zzᵀ. The symmetric pairing satisfies vᵀ DF v≥|z|² |v|²; the skew pairing |(DF v)·Jv|=|2(z·v)(z·Jv)|≤|z|² |v|². Therefore the total bond term is nonpositive for |g|≤Γ, no positive neighbor-margin assumption required. Sum and Gronwall give the fourth-moment contraction.

Now couple the true stationary field Z_t to the full original process X_t started from zero at time −L, sharing the future actual noise. The pair law is translation invariant on the torus. Strong Gibbs convexity gives E|Z_i|⁴≤C fixed. The pathwise global fourth (and second) norm contraction above gives for every point

    E|Z_i(t)−X_i(t)|⁴ ≤ C exp(−4Γr(t+L)),
    E|Z_i(t)−X_i(t)|² ≤ C exp(−2Γr(t+L)),

because the expectation of the sum is N times the point expectation. In particular all X_i(t) have uniform fourth moments on the whole construction interval, not O(sqrt(N)) norms. This permits remote initialization and locality scale in terms of the observed averaging volume alone, even if it grows much more slowly than the entire torus.

## 2. Localized rows and true Gaussian characteristic comparison

Choose any fixed count of smooth normalized spatial averaging windows each of physical radius ℓ on the lattice, with ℓ→∞ and ℓ/n_side→0 (fixed lattice spacing). The rows can be real compact-support normalized bumps or any deterministic unit row supported in a box of side O(ℓ) with |w_i|≤C ℓ^(−d/2). Let M=ℓ^d be the averaging volume scale. Centers may depend on volume and overlap; no independence of physical regions is assumed. Use a fixed finite set of physical times and fixed-dimensional linear/internal observations. The stationary movie latent vector is Z_ℓ, centered, with exact covariance S_ℓ.

Couple to zero-started X at −L with L=A log M, AΓr≥4. The spatial row coefficient l1 is ≤C√M, so using the pointwise L² error from section 1 and Minkowski gives normalized row error O(M^-3.5) or smaller, independently of total N. Construct auxiliary center outputs as in R145 using a graph ball of radius r_x=B log M, true local noise drivers and zero exterior, from the same initial time, keeping the original full-neighbor diagonal term. Comparison to zero-started full X uses nonpositive on-site difference and at most κ sqrt(Γ²+g²) per neighboring norm; the center L⁴ difference is then bounded by

    C ∑_(q≥r_x) [2d κ sqrt(Γ²+g²)(L+T_w)]^q/q!.

Unlike R145's coarse global bound, the prefactor C is independent of N because section 1 gave uniform point X fourth moments throughout the interval. Choose B sufficiently large relative to A so this is O(M^−5). Thus each center is O(M^−5) in L⁴ from X, has uniformly bounded fourth moment at the observed times, and depends only on drivers inside its radius-r_x ball.

Fix any unit direction of the finite-dimensional movie. Its auxiliary scalar sum has site summands ξ_i supported in a union of finitely many ℓ-boxes, centered, with ||ξ_i||₄≤C M^−1/2. The dependency graph degree is O(log^d M). Partition the torus into cubes of side b=floor(M^(1/(4d))) separated by corridors of width >2r_x (including the periodic cut). Inside the union of the finite ℓ-boxes, the number of removed sites is ≤C M (r_x/b+b/ℓ): along each coordinate the fraction of corridor sites in any interval of length O(ℓ) is O(r_x/b+b/ℓ); sum fixed dimensions/windows. The deleted sum has variance at most

    C (log M)^(d+1) M^−1/(4d)

from the finite dependence covariances. The number of interior cubes intersecting the support is ≤C M/b^d for large ℓ (each support box side ℓ≫b). Distinct interior sums S_j are independent. Their moments give

    ∑ E|S_j|⁴ ≤ C b^(3d)/M ≤ C M^−1/4,
    ∑ E|S_j|³ ≤ C M^−1/8,

the second via total variance bounded by the actual stationary true normalized linear variance (and deletion error). Therefore the R145 Taylor comparison with same-variance independent Gaussians gives, uniformly over all unit directions and volume,

    |E exp(iω·Z_ℓ)−exp(−ωᵀS_ℓω/2)|
      ≤ C(|ω|+|ω|²+|ω|³) M^−δ, δ=1/(16d)>0.

There is no assumption that S_ℓ has a unique thermodynamic limit. This remains true even when ℓ grows only slowly relative to the full side n_side: all locality, remote time and moment estimates now use M. R145's fixed Gaussian measurement smoothing and true Gibbs square-exponential tails/Jensen envelope now yield

    |KL(P_ℓ||P_ℓ^rev)−KL(G_ℓ||G_ℓ^rev)| ≤ A M^−η,

where G is the Gaussian of the actual noisy covariance, η>0. Same proof as R145: fixed-dimension Fourier inversion, log ratios controlled on a growing ball, sub-Gaussian complementary integrals.

## 3. Localized same-resource comparison: Gaussian but irreversible

Take one actual normalized local weight w_ℓ above, measure U=w·φ1 and V=w·φ2. Compare C+=(U+Z1,λV+Z2) and C0=(U+Z1,λU+Z2), each with the same spatial average, independent fixed Gaussian channel noises, sensor count, gain and calibrated per-channel SNR (R144 static variance bounds uniform for every unit spatial w). At the same fixed physical delay 0<h≤ |g|T/M_* from R144, the true cross-lag antisymmetry satisfies

    |E[U_0 V_h−V_0 U_h]| ≥ |g|T h >0

uniformly for all w, volumes and averaging radii. Hence the actual noisy C+ covariance and its Gaussian comparator remain irreversible with a uniform positive KL lower; the true C0 history remains exactly reversible by reflection. Meanwhile full true EPR is Θ(N), and under the stated known-model constraints even C0 identifies its dissipation density at volume-uniform finite record budget (R146).

This gives a particularly clean **physical spatial coarse-graining contrast**:
- For true driven scalar M1 in its certified noncritical window, a smooth local averaging radius ℓ→∞ at fixed physical times yields a vanishing true noisy reversal KL (R149), via Gaussianized measured fluctuations and even dynamical covariance.
- For true driven rotational M2, smooth local averages at ℓ→∞ also Gaussianize quantitatively in the true noisy movie KL, but an appropriately oriented equal-resource camera retains a strictly nonzero antisymmetric covariance and arrow.

Therefore it is not Gaussianity, volume growth or spatial averaging alone that determines direction detectability. It is which physical dynamical covariance and measurement symmetry survive coarse graining. The models have different microscopic interactions/internal variables and are both in explicit noncritical classes, not a common critical scaling comparison. No claim for the original deep M1 stationary critical regime or for two different critical exponents is implied.


## 4. Stricter covariance-matched blind controls (review refinement)

The duplicate-row blind camera above matches the channel count, spatial row, gain and each individual SNR, but its off-diagonal equal-time signal covariance differs from the allowed camera. There is a stronger exact control, without new data.

For any non-self-conjugate nonzero periodic Fourier wavevector k (2k≠0 modulo the lattice), take its normalized real cosine c and sine s. Compare the allowed (c·φ1+Z1, λ c·φ2+Z2) with the blind (c·φ1+Z1, λ s·φ1+Z2). Both have identical ±k Fourier support, sensor count, normalized row gains/noises, full equal-time covariance, and diagonal temporal covariances. Translation invariance gives equal cosine/sine variance and same diagonal lag functions; spatial inversion makes the cosine–sine lag covariance zero. Internal rotation gives identical component-1 and component-2 diagonal lags. At equal time the cross-component covariance of the allowed camera is zero by the rotationally invariant Gibbs law. Both blind entries are reflection-even, so its complete observed history law is exactly reversible. The allowed antisymmetric temporal witness is unchanged. Do not infer equality of finite-volume non-Gaussian one-frame joint laws; the Gaussian comparator one-frame laws do match. At the uniform or self-conjugate Nyquist mode, use only the originally stated per-channel-SNR duplicate-row control.

For localized signed-window sensors in d≥2 an analogous exact control uses a radial real compact bump ψ and a lattice-site-centered ball of radius ℓ. Choose real unit rows w1,w2 proportional respectively to ((x−x0)_1/ℓ)ψ((x−x0)/ℓ) and ((x−x0)_2/ℓ)ψ((x−x0)/ℓ). They have the same bounding physical footprint, gains, row norm, and differ only by a lattice coordinate exchange. True spatial coordinate exchange makes their same-component variances and diagonal lag functions equal; reflection of the first spatial coordinate reverses w1 but preserves w2, forcing their cross-lag covariance to vanish. Internal rotations supply the remaining same-component equivalence. The allowed (w1 φ1, λ w1 φ2) and blind (w1 φ1, λ w2 φ1) therefore match the complete equal-time covariance and diagonal temporal covariances with identical independent readout noises, and the blind entire history is exactly reversible by internal reflection. The allowed witness is unchanged because R144 applies to every unit row. This is a differential/signed local average inside the same footprint rather than two identical positive averages; both rows obey the R155 support and max-weight bounds. Again no identical non-Gaussian finite-one-frame law is claimed.

For the two-frame allowed Gaussian comparator, standardize each noisy channel to unit equal-time variance; the cross-time block is C=[[r,s],[-s,t]] (s here the normalized signed cross-lag, not the sine row). The reversed comparator transposes C. Frame sum and difference coordinates split the covariance into two 2×2 blocks with determinants (1+r)(1−t)−s² and (1+t)(1−r)−s². The reversal KL is exactly

    I_G = 2s² [ 1/((1+r)(1−t)−s²) + 1/((1+t)(1−r)−s²) ].

For r=t it simplifies to 4s²/(1−r²−s²). This is the **Gaussian comparator** KL with the true covariance, not the exact finite-volume nonlinear KL; R145/R155 controls their difference. At r=.4,t=.25,s=.15 the formula gives .105651290541049 nat, an algebra-check example and not a measured field. The stricter controls and comparator formula are refinements of the already established exact reflection and uniform nonzero witness.
