# R160 — Strict true population sign of the entire deterministic low-input Schur sector at both deep masses

31 December 2026. Original M1, fixed physical drive and zero external field, actual stationary law and cutoff, 0≤β≤.234. **A genuine analytical strengthening of R159**, using the verified stationary moment guard at collaborator ffb67b3 and the actual lifted high resolvent. The high response is allowed to depend on the full state; the low **input/test is deterministic in the state**. All deterministic low Fourier rows, including zero and first shell at both deep negative masses .15625 and .234, now have a strictly positive real Schur guard. This is not a result for arbitrary state-dependent low vectors and—notwithstanding the meaningful partial result—does not pass the original Gate D.

## 1. True fixed high resolvent and stationary population input

Let μ be the actual finite-box steady law, invariant under physical spatial translations, inversion and axis permutation. Use the already verified true stationary inequalities (R159 collaborator exact source CLOCK_GAP_ZH):

    z=E∫X², Q=E∫X⁴, r=z−6β>1.04,
    d=Q−z²≤12.5+3.5(r−1.04), G2=E||∇X||²<.5.

These hold for sufficiently large volumes throughout the original interval, not the R4/R5 finite-burn data. The independent arithmetic replay is in R159.

Choose the analytic metric parameter s=.24 (strictly inside the valid interval .0648<s<.25) and Fourier *proof split* cutoff k_c=.85, keeping the original physical cutoff of 1. R153's actual pointwise signed square gives d_s=9−6a²/s=6.57. On the high lifted state-dependent vector part H=(k_phys≥k_c), the true Feynman–Kac semigroup and stationary energy have gap at least

    λ_H=d_s k_c²−β≥6.57(.85)²−.234=4.512825.

Thus in the weighted state Hilbert space G_s=I−sK we have

    ||(ω−A_H)^−1||_(G_s→G_s) ≤ 1/(Re ω+λ_H) ≤1/λ_H,
    Re ω≥0.

The resolvent is **the actual high state-dependent block**, with the full state generator and actual stationarity as in R152; no frozen conditional Gibbs law, independently redrawn high noise, or covariance closure. It holds for the high band at the two deep candidates even if the full true μ lacks a uniform LS bound.

## 2. Deterministic Fourier response: keep the actual adjoint input/output asymmetry

Fix a normalized complex Fourier mode e_ξ, with k=|ξ|²<k_c² (real sin/cos follow by conjugacy). It is a deterministic vector in low spatial coordinates, independent of state X. Write J=Db, A=𝓛+J^T, low off-diagonal A_HL=P_H J^T P_L and A_LH=P_L J^T P_H. True translation and inversion give the mean linear tangent diagonal

    E[J e_ξ]=−(9k+r/6)e_ξ,
    E[J^T e_ξ]=−(9k+r/6)e_ξ.

The bare constant plus E X² term is therefore exact. Do not use an instantaneous low direct sign as if it already includes high feedback. We now bound the actual high Schur subtraction quantitatively.

For J applied to the deterministic Fourier row, after removing the mean,

    (J−EJ)e_ξ
      =P[−(X²−z)e_ξ/6+2a i(ξ·∇X)e_ξ].

Inside the projected expression the cross pairing between its real and imaginary factors is zero, so dropping only P in L² gives

    E||(J−EJ)e_ξ||² ≤ d/36+(4a²/3)k G2.              (1)

The factor 1/3 follows from actual axis permutation symmetry of μ. In contrast the **adjoint** includes an extra real gradient-divergence term:

    (J^T−EJ^T)e_ξ
      =P[{−(X²−z)/6+2a KX} e_ξ−2a i(ξ·∇X)e_ξ].

Keep the real active and cubic contributions together and bound their cross by Cauchy only here. Since ||KX||²≤||∇X||², this gives

    E||(J^T−EJ^T)e_ξ||²
      ≤ (sqrt(d)/6+2|a|sqrt(G2))²+(4a²/3)k G2.      (2)

These are genuine actual-state pairings; no independence assumption between X² and KX. The high projections discard the deterministic means exactly.

For the Schur feedback at complex frequency ω, let h=(ω−A_H)^−1 A_HL e_ξ. The output pairing in G_s is

    <e_ξ,A_LH h>_(G_s,μ) = E<h,J G_s e_ξ>^* ,

with the relevant real-part convention for complex vectors. The P_H component of J G_s e_ξ is the fluctuation term from (1), times (1−s k); dual weighted norm M_s=G_s^-1 incurs at most 1/sqrt(1−s). The actual high response norm is bounded by the true high resolvent and input (2) since G_s≤I. Hence, divided by ||e_ξ||_(G_s)²=1−s k, absolute Schur feedback has bound

    Pen(r,k)
     ≤ sqrt[(x²+u)((x+y)²+u)]/[sqrt(1−s) λ_H],       (3)

where x=sqrt(d)/6, y=2|a|sqrt(G2), u=(4a²/3)k G2. This includes **all realistic field-correlated high tangent paths**, not only the mean kernel of R151.

## 3. Exact rational margin throughout the original deep interval

For the numerator in (3) substitute the proven upper values, monotone in positive arguments:

    x² ≤ d_+(r)/36, d_+=12.5+3.5(r−1.04),
    y <.442,  u≤.0648 k.

For these substitutions x≥sqrt(12.5)/6>.589. The map sqrt[(x²+u)((x+y)²+u)] is concave in u≥0. Its tangent at 0 gives

    ≤ x(x+y) + 1.2 u,

because (x+y)/x≤1+.442/.589 and the tangent coefficient is half the ratio plus reciprocal, strictly below 1.2. Also concavity in r gives x≤.590+.083(r−1.04), and x²=d_+/36. The denominator sqrt(.76)·4.512825 is strictly above .871·4.512825=3.930670575.

The exact rational script verify_deep_deterministic.py therefore proves

    [Re <e_ξ,(ω−A_LL−A_LH(ω−A_H)^−1 A_HL)e_ξ>_G]
        / ||e_ξ||_G²
      ≥ Re ω + .01845390 + .13259914(r−1.04) + 8.98021711 k
      > .018,            Re ω≥0, β≤.234.            (4)

All displayed decimals in the inequalities are rounded down from strictly verified rational expressions; the proof uses true unweighted population moments, not sample-fit constants. The analytic split k_c=.85 leaves a sizable high block (~38.6% of modes); no original cutoff or measurement was changed.

Spatial translation covariance of actual J, 𝓛, G_s and the high projection implies that the entire deterministic-input Schur form has no mixed elements between distinct complex Fourier characters: apply simultaneous spatial translation of state and vector, then average. Thus (4) extends by Fourier expansion to every deterministic low spatial vector, with the same lower margin for its G_s norm. There is no illicit summation of single-mode bounds over a random state-dependent direction.

## 4. Exactly what is now closed

The deterministic low-input → arbitrary true state-dependent high response → deterministic low-output **diagonal-sector sign** is uniformly positive at both original deepest candidates and all smaller β, even as physical frequency tends to zero. This is stronger than R159’s harmonic X²-only bound, which could sign this deterministic sector only through .15625. It is also stronger than merely knowing the direct instantaneous mean low tangent is restoring, as in the R157 logical countermodel: here the actual full high resolvent correction has been paid.

The original susceptibility is nevertheless given by the true lifted gradient semigroup and contains a state-dependent low response. The remaining low block consists of low spatial vectors *as functions of all X*, not only deterministic Fourier coefficients. It can include correlations with the true low fluctuating environment. The field-dependent low input/response subspace was not bounded by (1)–(2), which use translation and unweighted true moments for deterministic input. In particular the deterministic Schur compression with mean l need not equal the full inverse on that mean sector after allowing zero-mean low fluctuations to couple back.

The positive margin therefore does not prove the full low Schur or resolvent gap, not even at β=.15625; it does not itself prove uniform actual χ or physical clock. The independent collaborator clock-gap lower already says a possible divergent response must acquire a nonzero fraction of state-dependent gradient fluctuations. R160 now localizes the unclosed cancellation specifically to the **state-adaptive low sector** and its coupling with the deterministic mean. The original deep shifted criticality remains undecided, original Gate D NOT PASSED.

## 5. Separate negative static diagnostic (secondary; no impact on proof)

For the R159 optional matrix reciprocal-weight correction, we also checked the original previously authorized R4/R5 low snapshots for both candidates, charging the unobserved high field rather than inventing it. With the R159 fixed parameters and f(X)=1/(A0+αX²), reconstruct only the recorded low band X_l and compare the projected f(X_l) fluctuation norm to the true f(X) by global Lipschitz constant and actual per-record missing high power ||X−X_l||²=z−||X_l||². Aligned scalar snapshots were checked against stored low zero coordinates. FFT grids 32 and 48 gave projected truncated-field variances agreeing to displayed floating precision. The old finite-burn partial-field archives are not a true stationary certificate.

At β=.234 the R159 worst-moment matrix variance threshold was .00169944. Nominal R4 fine truncated projected variance .00104267, unknown-high Lipschitz RMS .0279342; triangle charged lower .00001898. R5 fine truncated variance .00080661, unknown-high RMS .0365428, triangle lower 0. Thus these partial raw archives do **not** verify that proposed matrix variance threshold. The full result and script, including all coarse/fine/leave-one checks, are in RECIPROCAL_DIAGNOSTIC.json and reciprocal_diagnostic.py. The R8 full snapshots found in the workspace are from the *separate nonzero calibrated external field branch*, not used or combined into original F=0. No new integration or confirmation read.

The new proof (4) is independent of this negative diagnostic and independent of all physical archive samples.
