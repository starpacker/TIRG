# Original actual R3: two-parameter local camera-ratio theorem, and exactly why it does not yet prove Jp scaling

Use the original interacting finite box, original noisy five-frame cameras and h=.004, mathematical physical tangent family b_{λ,J}=b0+λVλ+JVJ, with VJ=−2P(φKφ), Vλ=∇ ∫φ|gradφ|². Both are declared original physical operators; this is an analytic variation, not retuning physical parameters or acquiring data. λ,J real and sufficiently small, original H=0, fixed r=u=1. The original one-parameter +β path has λ=J=−ε. All constants below depend on actual R3.

## 1. Full movie likelihood derivatives, uniform in a small physical chart

Actual stationary density ratio is jointly analytic in L² (finite-R physical response resolvent, bounded energy multiplication for quadratic fields). Uniform compact-chart quartic tail sandwich ensures all fixed positive/inverse moments. The finite-difference/interpolation argument in tirg_actual_R3_weak_camera_ordering §5 extends to every mixed derivative: use product Vandermonde differences, uniform L² Taylor remainder on a compact subchart strictly inside analytic radius and uniform L^m real-parameter moments. Dyadic differences converge uniformly in L^p for each desired finite p, and their limits agree with L² derivatives; r itself is L^p continuous by interpolation. Taylor through sufficiently many finite orders and interpolate yields actual C^k regularity in L^p for each fixed k, shrinking chart for p if needed. No complex L^p analytic extension or scale-uniform bound assumed.

The true path Girsanov factor for this two-field family is exp(λ Mλ+J MJ−1/2(λ,J)Q(λ,J)^T); finite R and true quartic passive tail give exponential moments of the fixed bracket matrix in a neighborhood. Hence path likelihood and observed conditional likelihoods are C² in L^p, with bounded derivatives on a small compact chart, and all required inverse moments bounded by Jensen. Chronological reversal is an isometry under the true passive baseline. This section is about full observed film laws, not finite moments only.

## 2. A exact factor J and symmetry forces one extra small factor

In the pure λ direction J=0 the drift is gradient, with quartic confining potential U−λ∫φ|gradφ|², so every stationary movie is reversible: D_X(λ,0)=0 for X=A,B, where D_X=l_X−l_X^R are full-film density differences relative to the actual passive reference. Original A has every measured Fourier x-charge odd, so the identical half-period translation and global field inversion argument gives exact D_A(−λ,−J)=D_A(λ,J). Thus ∂_J D_A(0,0)=0.

Use bounded actual L^4 Hessian of D_A on chart. The exact fundamental-theorem identity
    D_A(λ,J)=J∫₀¹ ∂_J D_A(λ,tJ) dt
and origin derivative zero imply ||D_A||_4≤C |J|(|λ|+|J|). With uniform inverse density L² and chi-square bound,
    **I_A(λ,J) ≤ C_A J² (|λ|+|J|)².**

This retains *both* physical mixed λJ and pure J² directions. Symmetry alone cannot make the J² term zero. It is consistent with actual prior pure-J² nonzero short-lag competitor, not silently discarding it.

## 3. B two-sided J scaling from actual fixed-gap signed witness

Let W be the same original B antisymmetric noisy linear-quadratic two-frame statistic as tirg_actual_B_weak_KL_floor, extended to the five-frame movie by taking the first adjacent pair. Its first actual pure-J stationary derivative is bounded away from zero at (0,0) by the actual finite-gap Hodge sign, Re J_h<−1.3338e−5. The expectation is C¹ (finite L^p response and finite polynomial witness moments). It vanishes on J=0, because the whole stationary movie is reversible there. Hence by continuity of its actual ∂_J derivative, on a sufficiently small real chart |E_{λ,J}W|≥ c |J|, sign fixed for J≠0. Its stationary second moment is uniformly bounded by actual quartic tail and original detector noise. The adjacent-pair symmetric triangular-discrimination KL inequality gives I_B≥c_B J². Full movie likelihood contrast D_B vanishes on J=0 and full L^4 derivative ∂_J bounded, so I_B≤C_B J² by same inverse-moment bound.

Combining, for all small λ,J with J≠0,
    **c_B J² ≤ I_B(λ,J) ≤ C_B J²,**
    **I_A(λ,J)/I_B(λ,J) ≤ (C_A/c_B)(|λ|+|J|)².**

No claim matching lower on A, no numeric two-parameter chart size, no actual physical fixed-g extension, no uniformity across critical R. This is an actual local two-field suppression theorem, anchored in an actual full time response, unlike a Gaussian selection rule alone. It pinpoints what remains for the intended critical Jp law: separate independently calibrated physical amplitudes, actual lower/upper on the signed leading combination, prove suppression/exclusion of pure J² if it decays more slowly than Jp, and maintain same dynamics time normalization / detector overlap / uniform tails along critical family. A finite box cannot establish the target exponent difference. Gate D remains open.
