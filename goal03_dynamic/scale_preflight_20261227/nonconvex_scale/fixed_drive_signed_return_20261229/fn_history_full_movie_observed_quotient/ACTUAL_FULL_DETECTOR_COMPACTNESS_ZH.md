# Actual original full B detector: strict no uniform inverse for hidden state parity even per finite R

No data. True original fixed-drive 4-label stationary mixture at an arbitrary finite Fourier cutoff R, original five-frame B camera (30 real whitened coordinates). Let X denote only its entire noise-free whitened latent movie and Y=X+N the actual detector, N independent standard Gaussian. Let Z0 be full hidden field at playback frame0 (law ρ_s). All fixed-R quartic stationary tails are established; fixed finite whitening factors positive. Thus E exp(C||X||²)<∞ for all finite C, by finite frame Hölder (no independence of latent frames required). No uniform-in-R tail constant asserted.

## 1. True complete noisy observation channel compact

For actual latent movie law ν (possibly singular) and m its Gaussian convolution, conditional expectation ℒ:L²(ν)→L²(m) is given by kernel φ(y−x)/m(y). Choose any finite M with ν(|x|≤M)>0. Then

 m(y)≥c_M exp[−(|y|+M)²/2].

Consequently, for some fixed-R finite C,

 ∫ φ(y−x)²/m(y) dy ≤ C exp(C|x|²+C),

because exponent −|y−x|²+(|y|+M)²/2 ≤−|y|²/4+(2|x|+M)²−|x|²+M²/2. Integrate in ν and use its exponential quadratic moments. Therefore the squared Hilbert–Schmidt norm ∫ν(dx)∫ m(y)dy |φ(y−x)/m(y)|² is finite. This proves compactness of the actual full noisy channel, no Gaussian assumption on physical latent law.

Any full hidden path/state function F, jointly distributed with X and independent detector conditional on X, satisfies E[F|Y]=ℒ E[F|X], composition of contraction and Hilbert–Schmidt. In particular the conditional operator K:F(Z0)↦E[F(Z0)|Y_B full five frames] is compact from L²(ρ_s) into L²(m_B). This explicitly allows all intermediate dynamics, all time/drive labels and complete geometry, not just one-frame observation.

## 2. Actual infinite neutral parity-odd state sector has no bounded inverse

Let q=X_0 denote real spatial uniform mode of field Z0 (NOT time index). Its actual ρ_s marginal has Lebesgue density by finite-dimensional ellipticity. Under inversion q→−q, under all physical translations q invariant. Define f_n(Z0)=sin(nq)/||sin(nq)||_{ρ_s}. Actual mixture symmetric under inversion, so f_n centered neutral odd. Riemann-Lebesgue gives ||sin(nq)||²→1/2 and for every test ψ∈L²(ρ_s),

 〈ψ,sin(nq)〉=∫ E[ψ|q=z] p_q(z) sin(nz) dz →0,

since integrand coefficient L1. Thus f_n unit-norm weakly null in the actual parity-odd neutral sector, and compactness implies **||E[f_n(Z0)|Y_B]||₂→0**.

Consequently there is no finite universal C even for this fixed actual box such that ||f||₂≤C||E[f(Z0)|Y_B full camera]||₂ on all translation-neutral odd state functions. This is actual noisy M1 observation law, not an artificial covariance or counterexample dynamical system. Physical d is one particular stationary parity score and may be much better observed; the statement does not show d's actual projection vanishes or has poor scaling. A source-specific relative quotient or regularity restriction is essential.

Moreover true p_B=||E[s|Y_B]||₂ does NOT generally equal ||K d|| since E[s|Z0]=d(Z0), but s and full movie can remain dependent conditional on Z0 (true dynamics differ by s). Full-state conditional projection is not a substitute for four-gap sign source operator. Kernel φ_+−φ_- of REPORT_ZH.md explicitly accounts for this dependence; we do not assert that derivative/Hodge source operator is compact merely from the above ordinary conditional operator. The exact observed sum/difference weighted source quotient remains the appropriate actual test.

This no-inverse result explains why hidden ||d|| cannot be bounded uniformly by measured drive direction using detector regularity alone. No physical pass or failure of critical Jp established, no new sampling.
