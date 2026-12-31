# R147 — Growing low-frequency camera budget still cannot recover the original M1 arrow in its certified noncritical window

31 December 2026. This extends the actual scalar interacting R138 theorem to a limited but growing spatial measurement budget, using the same model, physical drive, sharp cutoff and explicit noncritical window. **Not** a critical Gate D proof. No new integrations, confirmation-set access or changed physical protocol.

## The statement

Keep the original M1 zero external field, 0≤β≤1/800, true stationary LS/clock bounds for R≥10⁶, fixed physical time grid with a fixed number n of symmetrically spaced frames. Write V=R³ in the model convention. At each frame use the same whitened linear rows from a union of m_R real Fourier modes, with m_R/V→0. Let the total number of scalar noisy entries over all frames be d_R (it may now grow). Assume the whitened linear row operator at each time after extracting the normalized √V factor has Euclidean operator norm bounded independent of R and d_R. Reading any subset of distinct normalized real Fourier coordinates at their archived passive-reference Gaussian noise level satisfies this by the passive variance lower; duplicating correlated rows arbitrarily and counting their independent noises as the same resource is not allowed by this operator-norm hypothesis.

There are positive constants c_0,η,A independent of R,d_R such that

    d_R ≤ c_0 log(V/m_R)
      ⇒  D_KL(P_R||P_R^rev) ≤ A (m_R/V)^η.

Thus the true interacting noisy movie arrow still vanishes when the number of individually read infrared Fourier coordinates grows *logarithmically* with volume (as long as the fixed-frame dimension cap is satisfied). For example one may take m_R=floor(c log V), d_R=n m_R for sufficiently small c>0, and modes from the lowest wave numbers, all at the same correct physical frames. This improves fixed dimension R138; no claim for algebraically growing channels or continuum spatial readout.

With true EPR rate >2.4×10^-9 V on this same physical window, the retained fraction for a fixed positive-duration movie still tends to zero with bound O(V^-1(m_R/V)^η). Any classical postprocessing of the entire logged movie, even choosing which predetermined logged channels to inspect depending on earlier entries, cannot increase relative entropy (apply same Markov kernel to forward and reverse; direction classification cannot outperform access to the whole movie). This is not a bound on arbitrary new adaptive physical measurements with extra gain or feedback.

## 1. Uniform scalar slice bound despite increasing output dimension

Let δ=m_R/V. In the exact R138 proof a normalized scalar direction θ of the full latent movie splits into the n physical time blocks θ_j. Instead of treating every spatial readout entry as a separate transition term, group the whole row array at each time into its *single* spatial source vector

    F_j(X)=√V <A_Rᵀ θ_j, X−EX>.

Here A_R is the whitened spatial row operator in normalized coordinates. By the operator norm bound ||A_Rᵀ θ_j||≤K||θ_j||≤K, with Fourier support inside the same union of m_R modes. Only n transition time terms are involved, even as the number of spatial rows grows. The R136 actual Hessian fourth-trace estimate D E tr W⁴≤C m_R exp(C L), the R138 common gradient bound, stationary history L² and bracket estimates apply unchanged to each such source. Their constants use the source Euclidean norm, number of source modes and propagation time; the source Hessian is initially zero. The number of distinct time windows remains n. Consequently the R138 DDS and remote-history estimates yield the *same* one-dimensional W₂ comparison uniformly for all θ and all d_R:

    W₂(Law(θ·U_R), N(0,Var(θ·U_R))) ≤ C δ^α,  ||θ||=1,

for α>0 independent of d_R. No multivariate W₂ bound is inferred from this. The true centered latent movie U_R has the exact same-covariance Gaussian comparator by definition. Translation/inversion symmetry makes the comparator reversible for the same spatial rows at every symmetric time grid; this covariance argument is unaffected by dimension.

The true latent vector has a dimension-independent sub-Gaussian proxy in *every unit direction*: by actual non-Gibbs stationary LS Herbst for each linear time observable, the n-term sum is sub-Gaussian with variance proxy C n∑_j||A_Rᵀ θ_j||²≤C n K² by Hölder, without independent frames. Its covariance trace is ≤C_U d_R. After adding standard independent Gaussian noise, every unit direction of each forward/reverse true movie has a common proxy S², independent of dimension as well.

## 2. Retain the dimension dependence in Gaussian smoothing

Set d=d_R. A scalar slice W₂ bound gives the full characteristic-function comparison ≤ C|ω| δ^α for every ω∈R^d. For the true p, reversed q and common reversible actual-covariance Gaussian comparator after white sensor noise, Fourier inversion now keeps the exact dimension factor:

    sup |p−q| ≤ 2C δ^α (2π)^−d ∫ |ω| exp(−|ω|²/2) dω
              ≤ 2C √d δ^α (2π)^−d/2.

The last factor is the standard Gaussian density prefactor because E|G_d|≤√d. Gaussian sensor mixture densities satisfy

    p(y),q(y) ≤ (2π)^−d/2,
    p(y),q(y) ≥ (2π)^−d/2 exp[−(|y|²+C_U d)/2].

The lower bound is Jensen after factoring out the standard Gaussian, using centered true signals and E||U_R||²≤C_U d. It does not require a bounded signal or an independent-stationary-mode assumption. In particular

    |log(p/q)| ≤ (|y|²+C_U d)/2.

On B={|y|²≤ α log(1/δ)}, the ratio estimate |log p−log q|≤|p−q|/min(p,q) yields

    sup_B |log(p/q)| ≤ 2C √d δ^(α/2) exp(C_U d/2).

Thus for d≤c_0 log(1/δ) with c_0≤ α/(2 C_U) (if C_U=0 the constraint is vacuous), this is ≤2C√d δ^(α/4).

## 3. True tail bound with growing dimension

Take a 1/2-net of the Euclidean unit sphere with cardinality ≤5^d, obtained by a disjoint packing volume bound. For any y, max over the net of |v·y|≥|y|/2. The common directional sub-Gaussian proxy S² and union bound give

    P_p(|Y|≥x) ≤ 2·5^d exp(−x²/(8 S²)).

Integrating this tail from the radius x_0²=α log(1/δ) shows

    E_p[(|Y|²+C_U d) 1_(|Y|>x_0)]
       ≤ 2·5^d [x_0²+C_U d+8S²] exp(−x_0²/(8S²)).

Hence if also c_0≤ α/(16 S² log5), the complementary contribution to KL, bounded in absolute by half this expression, is ≤C (1+log(1/δ)) δ^(α/(16S²)). These constants are uniform for d_R≥1 under the stated cap. Combining with the ball bound, and absorbing polynomial logarithms, one can take η=min(α/8,α/(32S²))>0 and A independent of R,d_R for all sufficiently small δ. The remaining bounded δ values covered by the cap have bounded d and can be absorbed into A using the common second-moment and log-ratio estimates.

This proof makes the growing-dimension restriction explicit; it does not count a dimension-dependent Fourier inversion factor as a constant. With full individual low-frequency coordinates d_R=n m_R, the condition holds for tiny positive c in m_R=floor(c log V), whose physical cutoff shrinks to zero at increasing R. The precise c_0 is only sufficient and not numerically calibrated, and η is not a critical index. The independently proved R3 camera ordering pertains to a different finite-volume fixed-gap reference; it provides no lower bound for this growing window.

## Conclusion

Sparse growing spatial resolution does not automatically recover the hidden extensive dissipation's arrow. The previous theorem limited the camera to a fixed number of scalar entries; the new theorem allows a genuinely diverging number of low modes/entries without surrendering the true Gaussian-smoothed KL control. The key hypotheses are the actual explicit noncritical LS window, uniform sensor operator norm, translation/inversion symmetry and a fixed count of physical times. No inference outside that window, no common critical exponents, and no original Gate D pass.
