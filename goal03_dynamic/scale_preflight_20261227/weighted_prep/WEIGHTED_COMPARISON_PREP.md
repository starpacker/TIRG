# Near-stationary preparation without exact stationary sampling

Original active finite-cutoff continuous steady protocol and camera frames. The fixed comparison ν3 has certified D(μ||ν3)≤.000122430, strong convexity .996 I+.610K, and normalized Gaussian density second moment≤1.156698114261. It is not the actual stationary μ. This work solves exact expectation access to ν3 and improves genuine continuous burn-only bounds. Neither KL endpoint nor scale-slope/Gate D is claimed; no confirmation opened.

## 1. Exact randomized comparison normalizer from existing certificate

Let w=exp(H−φ), ν3=w γ/Z, both signs have common Z. Previously certified Z≥.999999999999999975373, Z≤1.028258800444136230504, Eγ w²≤1.156698114260690017029. Take c=6/5, survival r=1/2, independent w_i from γ, P(N≥n)=r^n. Set
    R=(1/c) Σ_{n=0}^N r^(-n) Π_{i=1}^n(1−w_i/c).
Then E R=1/Z exactly. Set m=1−Z/c, s=E(1−w/c)²≤.136596. Absolute convergence by Cauchy, and summing cross terms gives
    E R²= (1+m)/(c²(1−m)(1−s/r)) ≤1.337660000.
Expected number of weight draws is ONE. Signed values of R are allowed; it is an unbiased reciprocal, not probability. Independently draw γ initial Y and Brownian source. R w(Y) F(Y,Brownian) has exactly the ν3-prepared expectation without requiring an exact ν3 random state or falsely treating γ as ν3. For fixed centering f0, f0+R w(F−f0) is unbiased. The global quartic negative leading term makes w bounded mathematically (although naive supremum rejection is unattractive); weighted polynomial moments finite. Thus weighted multilevel telescoping from the previous checkpoint preserves unbiased true stationary expectation and finite work/variance under its hypotheses, with known independent normalizer finite second moment.

An alternative lag-one coupled independence MH estimate for ν3: X0,Y0 independent γ, X1 one independent-MH update, use common proposals/Gaussian/uniform thereafter to couple X_t,Y_{t−1}. Before meeting higher weight chain remains at its state (an acceptance by it forces both to accept). For max weight W, meeting hazard at least E[w/(W+w)]≥Z²/(W Z+Ew²). Finite moments of the initial max and w imply finite cost/variance for polynomial tests; exact coupled correction sums until meeting, no censoring. This is an unbiased expectation construction, not perfect sampling. For the physical MLMC route weighted preparation is simpler.

Two 2048-draw development sets: unnormalized w means 1.0235/1.0258 and second moments 1.0872/1.0947 for plus. Empirical reciprocal means .97266±.00622 and .98155±.00620, second moments 1.02516/1.04211; average randomized terms .953/.961. Independent 512 lag-one chains/row met in mean 2.184/2.186 updates, max 6, all correction sums complete. Values and SEs for first moments/energy/mode powers archived, no physical μ estimate.

## 2. Exact Gaussian mass-transport identity for comparison preparation

For sign σ let X=Y+σb e0. Ideal mass-tilted comparison ν3,δ ∝ exp(−δ A)ν3, A=||X||²/2. Choose initial transport
    h=−Q^(-1)Y/2−σ b Q^(-1)e0.
This exactly transports the tilted Gaussian reference at derivative δ=0 (covariance derivative and mean shift; the latter −σb/q0≈−σ.277068). For ν3 weighted law, integration by parts gives
    d E_{ν3,δ} Fδ /dδ = Eν3[∂δ F + ∇F·h] + Eν3[F s],
    s=h·∇log w−Eν3[h·∇log w].
Indeed δγ h = A−constant cancels the large energy score, leaving just weight gradient residual. Raw score was −A+EA. This is exact for ideal comparison tilt, not true stationary mass derivative; when used as differentiable initial map, the previous physical burn telescope still targets true derivative. Independent reciprocal estimation of Eν s or any centering moment permits unbiased covariance estimate, and common physical Brownian source.

Implemented exact polynomial gradient and radial derivative, sign-specific, checked direct centered finite difference to 2.61e−10. Two 2048-draw rows give residual score variance .0144–.0191 versus raw energy score .271–.305, improvement 15.22–20.50×. Direct and transported norm2 derivative means checked as noisy diagnostics; finite-sample discrepancies are not suppressed. No direct stationary μ claim.

## 3. Strict continuous burn-only gain from actual known comparison entropy

Anisotropic Talagrand (Bakry–Émery strong convexity) gives W2,L(μ,ν3)²≤2D, hence Euclidean W2≤sqrt(2*.000122430/.996) = .015679393276. This is a genuine near-prep coupling in the ACTUAL active model, not an estimate of unknown density ratio. Gaussian arbitrary initial coupling previous D2≤3.941134486. Couple actual stationary X and ν3-start Y synchronously; ||X_t−Y_t||₂≤.015680e^(−t). Higher Lp differences bounded by sums of physical/ν3 moments, transferred via existing exact Gaussian density second moments. Use actual mode-specific proper complex Gaussian moments rather than whole-field norm for each polynomial factor. For derivative, integrate tangent difference pathwise:
    |Z_t−H_t| ≤ e^(−t)|Z0−H0|
      + e^(−t)|X0−Y0| ∫₀ᵗ [1+(C_g+123(|X_s|+|Y_s|))|H_s|] ds.
Multiply by the polynomial witness gradient BEFORE Hölder; state mismatch enters through its small L2, not D_{3p} times all coarse constants. Initial H=h above differentiable map; finite-burn derivative bound is valid for that map, not a fabricated stationary derivative. Uniform tangent and state Lp by previous contraction. Account four fixed adjacent-frame monomials, reversal terms and finite .016 film length. Camera quadratic noise terms can be removed using exact physical stationary shift null; compare centered raw monomial witness. B weighting uses original coefficient absolute sum≤1.700657. All scalar roots and exponential bounds outward rational in near_prep_bound.py.

Strict active-only continuous burn error (no solver/step/statistical or passive control fee): at burn16 A resonance VALUE ≤7.410e−10 vs 1.8625e−7 same new bound with Gaussian init (~251×). At burn20 near value≤1.358e−11. A resonance MASS DERIVATIVE at burn28 ≤1.444e−9 vs Gaussian 2.925e−7 (~203×); burn30 ≤2.093e−10, burn32 ≤3.021e−11. B mass derivative at burn30 ≤4.446e−10. This is the first concrete tighter actual continuum burn tolerance from near comparison preparation and observable-specific Hölder. Original older global A derivative bound including passive required burn40 for ~1.1e−9; do not mix it numerically as same method/scope. Passive can be omitted from strict A estimate, or its own exact reversible initialization derivative priced. No strict time discretization or likelihood remainder follows.

## 4. Physical finite-step pilot, preserve negative

Two 16-path, h=.002 original physical implicit movies with weighted ν3 initial comparison, common proposals and Brownian innovations, transport initial tangent. Active sign weights combined before subtracting passive (passive weighted mean is zero in stationary limit, not necessarily finite burn). Independent exact-unbiased reciprocal and independently estimated residual score mean. At zero burn, predictor-martingale A resonance value variance raw parity→weighted 5.617e−10→3.613e−10 and 6.702e−11→4.425e−11; mass derivative raw→weighted 7.700e−11→5.778e−11 and 1.344e−11→9.093e−12. Adding exact ideal-tilt score correction in this tiny panel worsens mass variance (2.297e−10/2.139e−11), while initial transport alone is legitimate for unbiased limiting physical derivative (initial map need not match tilted law if burn corrections included). These are finite-comparison movie diagnostics, NOT actual stationary values; weak-signal variance remains large. Avoid mistaking ν3 closeness for resolution of KL.

Next: use exact weighted preparation in unbiased physical levels, and more importantly exploit **observable-specific coupled stationary-reference correction** of physical witness and relative signed density upper with actual invariant drift. Long burn and crude CIs still impractical. Paired physical scale/tangent estimators require control of BOTH lower and upper likelihood. No further confirmation or gate change.
