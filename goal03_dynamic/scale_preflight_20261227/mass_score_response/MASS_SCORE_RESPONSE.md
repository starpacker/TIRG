# Physical stationary mass response and short-window likelihood derivative

Original finite-cutoff continuous active stationary process, same physical g=.02, 123 real coordinates, five-frame duration T=.016. Consider only the local conservative mass perturbation B_ρ=B−ρX at ρ=0. This is not a correlation-length scan, and the bounds are on full physical mass sensitivity, not a camera KL derivative or a new I_A/I_B endpoint.

## 1. True stationary derivative in the energy space

Write μ for the actual stationary law, L=Δ+B·∇, v=B−∇log μ, L^- the stationary reversed generator. The previously exact contraction gives the actual μ Poincare inequality Var_μ φ≤μ|∇φ|²: the Markov semigroup has |∇P_tφ|²≤e^(−2t)P_t|∇φ|² and the stationary variance identity integrates this estimate. In particular both P_t and its adjoint contract centered L²(μ) at rate at least one.

The stationary mass derivative has a centered score h=∂_ρ log μ_ρ|₀ in the weak sense,
    μ h Lφ = μ X·∇φ.
One rigorous construction is to first replace X by a smooth compactly supported vector X_R in the forcing f_R=div_μ X_R. This is a centered L²(μ) source since μ is smooth and positive locally. Let h_R=∫_0^∞ P_t^- f_R dt. Then L^-h_R=−f_R, and μ h_R Lφ=μ X_R·∇φ. The dissipative energy identity with φ=h_R gives ||∇h_R||₂≤||X_R||₂. Applying the same to differences and using Poincare proves convergence in H¹(μ) as X_R→X in L². The limit is the stationary derivative: for smooth compact tests, differentiate the contractive stationary pullback, or equivalently stationary semigroup Duhamel, obtaining ∂_ρ μ_ρ φ|₀=−∫_0^∞ μ X·∇P_tφ dt, which equals μ hφ. Uniform finite moments and contraction in a neighborhood |ρ|<1 ensure the differentiation; local elliptic regularity yields the derivative of the positive stationary density on compact sets. Thus the weak score is adequate without assuming a pointwise global bound on it.

The energy identity is ||∇h||₂²=−μ X·∇h, so ||h||₂≤||X||₂. With A=||X||²/2, k=h+A−μA, one also has ||∇k||₂²=μ||X||²−||∇h||₂² and L^-k=−v·X weakly. The conservative part cancels exactly when v=0. No arbitrary stationary density model is substituted.

## 2. New clipped Hodge energy certificate

Use earlier fully verified original third Hodge F=H+K+T3 and score s, with v=U−P−S−s,
    v−δ_μ F=R0−s+ι_s F,
    ||s−R0/2||₂≤||R0||₂/2,  ||R0||₂,μ≤.006555103724023863318.
Set a=||F||_F, χ=min(1,c/a), F_c=χ F. Its δ_μ is divergence-free in μ and the residual w=v−δ_μF_c is also divergence-free. Exact product differentiation gives
    w=(1−χ)(U−P−S)+(χ R0−s)+χ ι_s F+ι_{∇χ}F
(up to the convention-dependent sign on the last contraction, irrelevant to its norm). In particular ||χ R0−s||₂≤||R0||₂, since χ∈[0,1] and s lies in the stated shifted ball. Pointwise (1−c/a)_+≤a/(4c), ||F||op≤a/√2 by skew symmetry, and ||ι_{∇χ}F||≤||DF||_F/√2 on a>c (zero otherwise). Hence
    ||w||₂≤ (||U−P−S||₄ ||F||₄)/(4c)
            + ||R0||₂(1+c/√2)
            + ||DF||₄ ||F||₄/(√2 c).
The cap is Lipschitz; smooth approximation and true Gaussian-polynomial moments justify the weighted weak divergence. This does not assert any unknown fourth moment of the score error.

Use A_R=min(A,R²/2), k_R=h+A_R−μA_R. For every test φ,
    μ k_R Lφ = μ (X−∇A_R)·∇φ − μ φ v·∇A_R.
Integrate δ_μF_c against φ∇A_R: skew kills the Hessian of A_R, leaving the contraction with ∇φ; integrate the w contribution by divergence-freeness using A_R−R²/4. There exists an explicit L² vector b_R such that μ k_R Lφ=μ b_R·∇φ, with
    ||b_R||₂ ≤ ε_R+||F X||₂+R²||w||₂/4 = B_R,
    ε_R=||X 1_{||X||>R}||₂.
Here ||F_c ∇A_R||≤||FX||, not the product of global field norms. Energy and Poincare give ||∇k_R||₂≤B_R, ||k_R||₂≤B_R. Consequently ||∇k||₂≤B_R+ε_R and ||h||₂≤sd_μ(A)+B_R+ε_R. All quantities on the right are priced from real actual-μ polynomial or tail certificates.

## 3. Exact short-window derivative of the time arrow

For additive path diffusion coefficient √2, the mass alteration is conservative. At a fixed realized latent path, the log forward/reverse likelihood ratio changes between nominal and perturbed mass by
    ℓ_ρ−ℓ_0 = log(μ_ρ/μ)(X0)−log(μ_ρ/μ)(XT)−ρ(A(XT)−A(X0)).
This follows from the Stratonovich gradient integral, equivalently localized Girsanov and reversal. Therefore ∂_ρℓ|₀=k(X0)−k(XT). This is precisely the antisymmetric score correction, not the whole mass Fisher.

A new short-time H^-1 estimate avoids requiring L^-k in L². Let d_T=E_μ[(k_R(XT)−k_R(X0))²]=2(||k_R||²−⟨k_R,P_Tk_R⟩). The forcing identity and semigroup energy yield
    d_T ≤ 2 B_R sqrt(T ∫_0^T||∇P_t k_R||²₂ dt)
        = 2 B_R sqrt(T (||k_R||²−||P_Tk_R||²)/2)
        ≤ 2 B_R sqrt(T d_T/2).
The last inequality uses ||k_R−P_T k_R||²≥0. Thus sqrt(d_T)≤√(2T) B_R; this needs only divergence-form forcing in L² and stationary semigroup contraction, not reversibility. Approximation by resolvents justifies the identity for H¹ and weak forcing. Add the discarded potential at the two stationary endpoints:
    ||∂_ρℓ||_(2,P) ≤ √(2T) B_R + 2||A−A_R||₂.
The same norm holds under reversal Q. This is the exact endpoint cancellation that a full path drift-difference norm would miss.

The mass score of the forward physical path itself is h(X0)−(1/√2)∫ X_t·dW_t, by conditional Girsanov. Martingale orthogonality gives its Fisher ||h||₂²+(T/2)μ||X||². Reverse has the same Fisher; every convex forward/reverse mixture, sign mixture, or fixed camera compression has no larger scalar Fisher by conditional Jensen. The endpoint derivative bound for an individual sign must NOT simply be carried over to the sign-mixed log ratio: different sign posteriors create an extra covariance. This is the next term to control for camera A. A fixed-mass Fisher is not a uniform bound over an unvalidated physical scale interval.

## 4. Actual coefficient replay and numerical bounds

Exact rational original-cube orbit coefficients of F, DF and signed FX computed in form_moments.py. Form Frobenius L4 ≤.1387361864312, full derivative tensor L4≤.8003673386253, signed radial action L2≤.0681118213133. Independent norm derivative identity and independently expanded full fixed output Wick multiplication (zero mode and visible (1,0,0)) verify 51,931 radial coefficients across 200,166 marked visits. All are original full-cutoff physical-polynomial norms via Gaussian density radius; no trajectory or reference density assumption. The t=1 etc Gaussian norm² MGF prices the mass gradient tail and discarded potential; the potential variance is centered at exact Gaussian mean and transferred using variance of its square.

At R=5,c=5.2, rigorous conditional upper bounds: B_R≈.43214, ||∇k||₂≤.456608412786, ||h||₂≤1.269677511123 instead of 2.114789776142. The original physical T=.016 path mass Fisher decreases from generic 4.508114483652 to 1.647859668627, 2.74-fold. At R=5.1,c=5.2, the new short-window antisymmetric endpoint score derivative ||∂_ρℓ||₂≤.083327998114 (under either sign of time and either active drive sign). These are strict original physical auxiliary bounds conditional on prior density and Hodge certificates. They do not price the paired camera signed derivative itself or establish any scale slope. No confirmation set, Gate D remains not passed.

The remaining obstacle for the paired direct KL-ratio proof is to retain the actual camera A sign cancellation in its conditional signed derivative and price the common-scale denominator weighting. The endpoint bound provides an actual physical source-level reduction and the Fisher gives the denominator response budget. Avoid interpreting the mass parameter as independently measured ξ or extrapolating this single-point bound.
