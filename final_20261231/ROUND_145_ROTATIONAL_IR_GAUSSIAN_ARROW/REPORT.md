# R145 — Infrared Gaussianization does not imply arrow blindness

31 December 2026. Analytic research extension of R144 (interacting rotational, strictly convex, fixed-spacing lattice). **Not a critical Gate D pass**, not a physical simulation or a new confirmation test. This separates the mechanism of scalar M1 IR blindness from Gaussianity itself.

## The theorem

Take the exact R144 lattice with fixed d≥1, periodic n^d=N sites, r,u,Γ,T>0, κ>0, 0<|g|≤Γ and nonzero quartic interaction. Let a finite collection of real normalized Fourier modes (possibly changing wavevector with n) be observed at a fixed finite set of physical times 0≤t_1<...<t_m≤T_w. More generally each fixed number of spatial/internal linear rows may obey max_i |w_i|≤K/√N, with a fixed row norm bound. Let Z_N be the finite-dimensional stationary latent vector. It has mean zero. Denote its exact covariance by S_N. There are C,δ>0 independent of N with

    |E exp(i a·Z_N) − exp(−aᵀ S_N a/2)|
      ≤ C (|a|+|a|²+|a|³) N^(−δ).

The comparator is a Gaussian of the **actual** covariance, not a modified or fitted drift, and no convergence of S_N is needed. For the same fixed positive Gaussian readout covariance (independent per frame), P_N denotes the true movie and Q_N its time-reversed distribution. If G_N is the centered Gaussian of the true observed covariance Σ_N and G_N^rev uses the reversed covariance, then for C',η>0

    |D(P_N||Q_N) − D(G_N||G_N^rev)| ≤ C' N^(−η).

For the C+ pair in R144 at any fixed 0<h≤ |g|T/M_* and fixed λ>0, this comparison has a nonzero antisymmetric lag covariance; its true noisy KL stays bounded below uniformly over N while the hidden physical EPR is Θ(N). For C0 the true arrow vanishes exactly by reflection. This remains true on an arbitrary normalized real low Fourier mode k_N→0 (including the centered uniform mode). Thus there are true, genuinely interacting noncritical systems with extensive dissipation and Gaussian infrared time records **either reversible or irreversible**, depending on their covariance selection rules. The M1 and M2 fixed points are different; no common critical exponent claim follows.

## 1. Global synchronous contraction and point tails

Use extensive H and physical time as in R144. For two trajectories driven by the same Brownian path, write v=x−y. At each site along the straight interpolation z between its two values, the quartic Hessian is u(|z|²I+2zzᵀ). For the local contribution to v·[(−Γ I+gJ)∇H(x)−(−Γ I+gJ)∇H(y)],

    vᵀ J [u|z|² I+2u zzᵀ] v = 2u(v·Jz)(v·z),
    |2(v·Jz)(v·z)| ≤ |z|² |v|².

Consequently the quartic contribution is nonpositive for |g|≤Γ. The spatial Laplacian is symmetric and commutes with constant sitewise J, hence its skew contribution to the *global* quadratic derivative is zero. The positive mass contributes −Γr||v||² and the dissipative Laplacian is nonpositive. Pathwise,

    ||x_t−y_t||₂ ≤ exp(−Γr(t−s)) ||x_s−y_s||₂.

Here ||·||₂ is the extensive Euclidean norm across sites. The actual stationary law is Gibbs, strong Hessian ≥rI, so individual component and arbitrary normalized linear projections are sub-Gaussian with variance proxy T/r (Gibbs log-Sobolev / Herbst); every site has uniformly bounded fourth moments. In particular E||X||₂²≤2NT/r and (E||X||₂⁴)^(1/4)≤C√N.

Let ℓ_t=A log N with AΓr≥4. Couple a stationary path Z to one X started from zero at time −ℓ_t, with identical subsequent noise. For any t in [0,T_w],

    (E||Z_t−X_t||₂²)^(1/2) ≤ C √N exp(−Γr ℓ_t),
    (E||Z_t−X_t||₂⁴)^(1/4) ≤ C √N exp(−Γr ℓ_t).

The measured rows have bounded norm, so the measurement error in L² is O(N^−3.5) for the chosen A. At *any* time in the whole construction interval [−ℓ_t,T_w] even the very coarse estimate ||X_i(t)||_(L⁴)≤C√N is enough below.

## 2. Local noise approximation without a stochastic independence assumption

For each site i consider its graph-distance ball B_i of radius ℓ_x=ceil(B log N). Construct an auxiliary trajectory restricted to B_i, starting from zero at −ℓ_t and with zero Dirichlet exterior; keep the full-model diagonal Laplacian coefficient 2d, same drift parameters, and the same physical white noise on sites of B_i. These auxiliary fields are mathematical couplings, *not* additional physical trajectories or changes of the target protocol. Their center outputs depend only on Brownian drivers within B_i, so two sets of outputs with disjoint unions of balls are independent. The outputs have zero means, because zero initial condition, isotropic noises, and rotationally covariant drifts preserve global internal rotations.

To compare with X on B_i, noise cancels in the difference. Write b_j(t)=|X_j(t)−X_j^(B_i)(t)| for j inside the ball. The previous on-site monotonicity and nonpositive diagonal mass/Laplacian part give the scalar Dini derivative upper bound

    D⁺ b_j ≤ K_0 sum_{k~j,k in B_i} b_k
             + K_0 sum_{k~j,k outside B_i} |X_k|,
    K_0 = κ sqrt(Γ²+g²).

It holds also at zero norm by the upper Dini derivative. The initial differences vanish. The coefficient matrix is nonnegative, so Volterra iteration / matrix exponential comparison bounds the center error by a sum over paths reaching outside B_i. A path has at least ℓ_x+1 steps, there are at most (2d)^q paths of length q, and its iterated time integration is ≤(ℓ_t+T_w)^q/q!. Minkowski and the crude full X point L⁴ bound give

    ||X_i(t)−X_i^(B_i)(t)||_(L⁴)
      ≤ C√N sum_{q≥ℓ_x} [2d K_0(ℓ_t+T_w)]^q/q!.

This bound holds uniformly on the whole construction interval. Since ℓ_t=O(log N), choose fixed B sufficiently large that for large N the ratio of the argument to ℓ_x is <1/(2e) and the tail ≤2(e·2dK_0(ℓ_t+T_w)/ℓ_x)^ℓ_x. Increasing B makes this O(N^−5), or any desired fixed power. Thus at the observed times the auxiliary center outputs have uniformly bounded L⁴ (by closeness to stationary Z_i), and the full normalized measured vector built from these local centers differs in L² from Z_N by O(N^−3) (use sum of absolute spatial row entries O(√N)). There is no assumption of independence of the stationary field itself.

For all sufficiently large n, ℓ_x≪n, so periodic wrapping does not alter the graph-distance or path count argument.

## 3. Gaussian approximation of the actual movie

Fix an arbitrary unit vector a in measurement space (the dimension is fixed). The real scalar projection of the auxiliary measured vector is a sum of site variables ξ_i of mean zero satisfying ||ξ_i||_(L⁴)≤C/√N, uniformly over a. Their dependency graph has degree O(ℓ_x^d) because disjoint radius-ℓ_x driver balls are independent. The variables contain data at all specified physical times, not merely static marginals.

Partition the torus into cubical interiors of side b=floor(N^(1/(4d))) separated in each direction by corridors of width at least 2ℓ_x+2; handle boundary leftovers by treating them as corridors, including separation across the periodic cut. The removed site fraction is O(ℓ_x/b+b/n). Sums over distinct interiors are independent. The sum over the removed sites G_N has

    E |G_N|² ≤ C (ℓ_x+1)^d · (# removed)/N
             ≤ C (log N)^(d+1) N^(−1/(4d)).

This follows by expanding covariances; only O(ℓ_x^d) neighbors per site can contribute, each covariance O(1/N). The leftover b/n term decays faster. Hence ||G_N||₂≤ε_N=C(log N)^((d+1)/2)N^(−1/(8d)).

For interior block sums S_j, Minkowski gives ||S_j||₄≤Cb^d/√N. There are at most C N/b^d blocks, yielding

    ∑_j E|S_j|⁴ ≤ C b^(3d)/N ≤ C N^−1/4.

Moreover ∑_j E S_j²=Var(∑ S_j)≤C, since the stationary true projected variance is bounded by strong Gibbs convexity and the block approximation in L² is O(ε_N). Hence ∑ E|S_j|³≤(∑ E S_j²)^(1/2)(∑ E S_j⁴)^(1/2)≤C N^−1/8.

For an independent centered scalar S_j, Taylor's formula for exp(ix) to second order and a same-variance centered Gaussian G_j imply

    |E exp(it S_j)−E exp(it G_j)|
      ≤ C |t|³ [E|S_j|³ + (E S_j²)^(3/2)]
      ≤ C' |t|³ E|S_j|³.

Telescoping the characteristic-function products (all factors have modulus ≤1) proves comparison with variance ∑ E S_j² at error ≤C |t|³ N^−1/8. Replacing the block sum by the true scalar changes its characteristic function by ≤ |t| O(ε_N), and changes its variance by O(ε_N) by uniform bounded L². The change of Gaussian characteristic function is ≤t² O(ε_N). Therefore, uniformly over any unit a,

    |E exp(it a·Z_N)−exp(−t² aᵀS_N a/2)|
        ≤ C [(|t|+t²) ε_N + |t|³ N^−1/8].

For example any δ<min(1/(8d),1/8) works (asymptotically); choose δ=1/(16d) for simplicity. The full asserted finite-dimensional comparison follows with t=|ω| and unit a=ω/|ω|. It is an estimate against the actual covariance even if the sequence of covariances does not converge.

## 4. Gaussian noisy relative entropy comparison

Add the fixed nondegenerate Gaussian sensor noise, independent of the field and identically calibrated in the two directions. Whiten it by a time-reversal-compatible linear map (same per-frame noise and rows). The Fourier bound of section 3 multiplies by exp(−|ω|²/2), so Fourier inversion gives

    ||p_N−g_N||∞ + ||q_N−g_N^rev||∞ ≤ C N^−δ.

Dimension is fixed; all normalizations fixed with N. Here p_N and q_N are true noisy densities, and g_N and g_N^rev the Gaussian comparators with true covariances. The reversal of the comparator follows because reversing the true movie permutes its covariance, not from an additional model assumption.

All four centered laws have a common uniform sub-Gaussian squared-norm tail because each true latent coordinate has the Gibbs linear sub-Gaussian bound, the dimension is fixed, and the sensor is Gaussian. Also each density is bounded above by the standard Gaussian kernel supremum; for the noisy true density, Jensen applied to exp(y·U−||U||²/2) gives p_N(y)≥c φ(y), with φ standard Gaussian and c>0 uniform by E||U||²≤C. Same for q_N and for the Gaussian comparators (equivalently add noise to the true-covariance latent Gaussian). In particular absolute log-density ratios are bounded by C(1+||y||²).

On the ball ||y||²≤δ log N, the relative pointwise density differences are O(N^−δ/2), hence the log density differences are O(N^−δ/2). Write

    p log(p/q)−g log(g/g_rev)
      = p[log(p/g)−log(q/g_rev)] + (p−g) log(g/g_rev).

Its integral over the ball is O(N^−δ/2) plus O(N^−δ) times a polylog factor from integrating the last term. On the complement, the uniform tail and log-ratio envelope bound the absolute integrals by O(N^−cδ) for some c>0. This proves the claimed positive-power KL comparison without invoking continuity of differential entropy under weak convergence.

For Gaussian covariance Σ_N and reversed covariance T_rev Σ_N T_revᵀ, same determinant, the comparator KL equals

    (1/2)[tr((T_rev Σ_N T_revᵀ)^−1 Σ_N) − dim].

For C+ from R144 the true noisy covariance has cross-time antisymmetric entry difference λF_w(h), with absolute size at least λ|g|T h uniformly over N. The Gaussian shares these entries, so it cannot be reversible; the same quadratic witness or the compactness of bounded positive covariances gives a strictly positive Gaussian KL lower. The true KL was already bounded in R144 nonasymptotically. For C0 exact full-history reflection makes comparator and true KL zero. No order-of-limits assertion in λ→0 as N→∞ is needed for the approximation; the nonasymptotic R144 detection bounds already give an all-N statement uniform in λ.

## 5. Why this changes the interpretation

For the scalar parity-invariant driven M1, actual two-time Fourier covariance is reversible, so any Gaussian limit of the normalized IR movie is time reversible; in the explicit noncritical window the true noisy KL vanishes with a positive power by R138. For rotational two-component M2 the allowed IR movie is also Gaussian to positive-power noisy KL accuracy, yet the true covariance retains an antisymmetric cross-lag entry. At matched resources, an internal reflection-blind camera loses it exactly, and a rotated camera retains it at nonzero cost-independent magnitude.

The physical criterion is therefore whether the real limiting dynamical covariance is symmetric under the observer's time reversal, not whether the low-frequency field is Gaussian. This is a controlled contrasting pair of genuine quartic interacting noncritical fields, plus exact full-state EPR and model-constrained identifiability. It is not a proof of common criticality, a new measured exponent, a claim of universal Gaussianization outside the stated contracting regime, or a priority claim for Gaussian covariance irreversibility. Original Gate D remains unpassed.
