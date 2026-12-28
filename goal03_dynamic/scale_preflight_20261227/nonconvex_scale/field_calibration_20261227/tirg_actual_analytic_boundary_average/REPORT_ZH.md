# True passive fixed-camera reached gradients: averaged analytic split boundary price

The original physical sharp cutoff P_R, actual Galerkin μ and dynamics, original h=.004 kept exactly. Choose only an *analytic conditional decomposition radius* ρ in [αR,βR], 0<α<β<1, inside a verified safe high band (a_H(ρ)≥c if required). This changes no simulator, data, camera, fit parameters or acceptance. Relevant to previous sharp high/low boundary terms at fixed external camera charges b,c,b±c; not arbitrary nonlinear convolution.

## 1. Deterministic Fourier crossing measure

M_q is multiplication by fixed spatial Fourier character e^{iq·r} (complex normalization), P_ρ spectral radial projection, applied to any retained full field Z. For each p, [P_ρ,M_q] shifts p→p+q with coefficient ±1 only if radius ρ lies between |p| and |p+q|. This interval length ≤|q|. Hence exactly
 **∫_{αR}^{βR} ||[P_ρ,M_q] Z||² dρ ≤ |q| ||Z||².**
For real cos/sin multiplication factor ≤constant by splitting ±q, and P_R may be inserted on outputs; choose ρ≤βR<R−|q| for large R, so original outer physical cutoff does not change any crossing. This uses no spatial L4 bound, no typical shell assumption and no Gaussian covariance. Individual ρ may be bad (resonant shell); the average is guaranteed.

For any finite collection of actual random full fields Z_j and bounded fixed charges q_j, Fubini gives
 (1/((β−α)R))∫ dρ Σ_j E ||[P_ρ,M_{q_j}]Z_j||² ≤ C R⁻¹ Σ_j |q_j| E||Z_j||².
Existence of one deterministic split within safe interval paying sum follows. Can also say set of radii paying a larger multiple has relative measure≥1−1/m. Choice uses only passive energy/objective independent of arrow; not a tuned physical model/acceptance. If all charges fixed b,c,b±c, factor O(R^-1). No claim for q of order R or nonlinear multiplication with broad Fourier support.

## 2. Actual original-time reached camera gradients paid by passive energy

For actual smooth bounded detector f, u_t=P_t f at actual passive Gibbs, full engineering gradient vector Z_t=∇_X u_t (identify Fourier coefficients, no assumption it remains low). The exact energy identity
 ∫₀ʰ E||Z_t||² dt=(||f||²−||P_h f||²)/(2D)≤||f||²/(2D).
Take Z_j as these true reached f_b,g_c gradients, integrate over t before averaging ρ. Then there exists *one analytic radius* in safe interval, independent of time and of arrow sign, with
 **Σ_{f∈{f_b,g_c},q∈fixed charges} ∫₀ʰ E||[P_ρ,M_q]∇P_t f||²dt ≤ C_h R⁻¹ (||f_b||²+||g_c||²)/D.**
Actually C contains charge sum and interval width, no need bound derivatives of reached fields or low support. With actual finite test family, covariance-weighted or bounded time weights extend by Fubini. Can combine with true normalised full field Z=ψ (E||ψ||²=O(1)) to choose same radius paying static crossing energy too. This is a genuine fixed-time camera-specific boundary residual attenuation on interior analytic cuts.

Caveat: original sharp physical outer boundary itself not averaged, and [P_ρ,M_{ψ²}] has all transfer charges and no small fixed-q factor. Nor bound arbitrary high current product with this deterministic commutator energy (Cauchy still requires actual paired source norms). Applying to prior high Hodge/thermal fixed-charge boundary terms is legitimate only when they contain exactly such a linear shift, not as general proof of low spectral support. It cannot delete low zero/triad return or infer relative Jp. No new physical integrations, Gate D unchanged.

Independent audit: since the Fourier crossing estimate is pointwise deterministic in Z, the same averaging holds under any nonnegative random/time scalar weight W(X,t) independent of the chosen analytic radius, with right-hand side C R^-1 E∫ W||Z_t||². Thus true existing reached gradient weighted energy estimates can pay the matching weighted boundary products. It does not authorize factoring the weight or using radius-dependent conditional source W_ρ. No new moment assumptions.
