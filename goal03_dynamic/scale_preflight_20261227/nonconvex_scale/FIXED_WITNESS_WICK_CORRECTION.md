# Physical fixed-camera witness: detector-exact Wick/OU resolvent and first Duhamel correction

Original R3 zero-external-source model, continuous stationary passive reference. Camera A and its preexisting frozen allrows_6 quartic witness unchanged. No new physics, finite-g, scale exponent or confirmatory acquisition. This is the targeted dual developed in FIXED_CAMERA_WITNESS_DUAL.md.

## 1. Correct conditional witness: observed Wick, not raw quartic

Earlier raw-clean time-odd quartic and observed Wick witness may have equal stationary **expectation**, but they are not the same conditional u(x). Keep detector Gaussian Wick subtraction fixed. Choose auxiliary OU q=2.974+K **the same reference covariance as the frozen witness**. Conditional expectation over actual detector first removes the same-frame detector variance from the Wick covariance; the remaining subtraction is the stationary OU clean covariance. Then for each time pattern t and weight w,
    Eγ[:∏_i Y_{t_i,k_i}: | X0=x]
       = exp(−∑ q_i t_i) :∏_i x_{k_i}:_γ.
Thus the observed conditional uγ is purely rank-four Wick, even if there are opposite-mode pairs (no extra rank-two term from the raw-clean approximation). Divide coefficients by sum q_i to obtain the exact continuous OU resolvent ψ0. This does not change the observed polynomial. Numerically independent direct conditional moment audit 4.79e−20 and gradient check 8.58e−15.

Actual original passive Gibbs n128 starts, seed626, two independent inner replicas each antithetic +/- Brownian paths. Paired true passive numerical trapezoid h=.001/.0005 with exact OU reference common increments and actual detector integrated analytically. uγ RMS5.858e−6, ψ0 RMS5.233e−8, ∇ψ0 RMS7.422e−7, C∇ψ0 RMS1.517e−7. rψ0=(u−uγ)+C∇ψ0; cross product of independent inner residual estimators estimates squared conditional norm with no within-replica variance bias. Fine numerical mean1.0361e−12 ±3.920e−13 nominal SE; coarse1.0406e−12±3.835e−13. Paired coarse/fine difference −4.47e−15±3.09e−14. Not a continuum or confidence upper. Target dual residual of order 10^-6 is much smaller than full-path score variance quantities. Raw rows and replayable source saved.

## 2. First Duhamel correction in closed Wick form

Consider physical passive drift B0=−qX+C, C=(mref−1)X−ΠX³/6. Interpolate auxiliary drift −qX+ε C, with same fixed initial x; derivative of its conditional camera statistic at ε=0 is
    u1(x)=∑_(patterns,i) w ∫_0^{t_i} e^(−q_i(t_i−s))
        Eγ[C_{k_i}(Y_s) :∏_(j≠i)Y_{t_j,k_j}: |x] ds.
This is the first Duhamel correction, not an approximation to all orders. The projected gradient-square active perturbation is not used here; these are actual passive dynamics conditional corrections.

C has stationary Gaussian Wick ranks 1 and3:
    C_k = [mref−1−(∑1/q)/2] X_k − (1/6)∑_(a+b+c=k) :X_a X_b X_c:.
For each Wick block of C at s and remaining external Wick block of three observed modes, contract only pairs across blocks, with stationary covariance e^(−q|s−t_j|)/q for opposite Fourier modes. Each remaining mode gives the initial Wick factor exp(−q time). This follows the Wick product identity and exact OU conditional Wick expectation, including detector covariance already removed. A selected k-element subset of external legs contracted to a rank-r symmetric ordered block contributes r!/(r−k)! times all ordered uncontracted legs of required total momentum; use sorted tuples with multinomial multiplicity. Coefficient integrals split at the finitely many crossed frame times: on each interval the integrand is a single exp(a+b s), integrated by expm1 (b=0 limit). Thus u1 is an explicit degree≤6 Wick polynomial; no numerical time quadrature error in coefficient formula (evaluation of exponentials still floating). Direct 6/12/24 Gauss-Legendre audit of conditional Gaussian derivative gave 1e−21 agreement, and independent stochastic conditional product computation is not required for coefficient construction. The first code attempt used sum q rather than sum 1/q in Wick rank-one coefficient, resulting in failed audit; corrected and revalidated. Failed intermediate not used.

To improve the resolvent, solve
    −Lγ ψ1 = centerγ[u1+C·∇ψ0].
The product C·∇ψ0 is the same cross-block contraction with all times zero and no time integral. Divide each nonconstant Wick monomial by sum q of its indices. Exact first correction residual
    rψ01 = u−uγ−u1+γ(u1+C·∇ψ0)+C·∇ψ1.
Here γ source constant numerically −6.62e−24 (approximately zero; do not assume exact unless symmetry derived). Conditional physical u still unknown, and actual passive second and higher Duhamel terms still unpriced. The code builds 14,242 Wick coefficients in each source, 14,241 corrected resolvent, ~19,150 expanded raw monomials. The deterministic builder reproduces compact coefficient archive SHA256 09a132dbb8ac5e5b9adc60897e2ce0c808d7103d7b406d0271e677d0ede17649 (archive reproducible from code; not required for running). Independent direct u1 quadrature and static C∇ψ0 agree 8.47e−21 and3.13e−21 respectively. Independent seed628 n96 passive Gibbs u1 RMS1.2804e−6, ψ1 RMS2.55e−8, C∇ψ1 RMS6.89e−8.

Replaying paired original seed626 with frozen analytic ψ1 reduces fine residual squared conditional cross mean 1.0361e−12→4.8672e−13, nominal SE3.189e−13 after correction. This is approximately 53% point reduction but unresolved statistically and continuum. No fitting of polynomial coefficients to physical residual or the witness test values; all derived analytically. 

## 3. First-score error pricing without the large current norm

The earlier generic error multiplied ||h a−hbar abar||₂ by the test-resolvent differential error, wasting most of the gain. In the centered gauge let b_c=b+c DB0 e0, ε=h_c−hbar_c=h−hbar, −Lψbar=ubar. Exact product identity gives
    E[(h_c a−hbar_c abar)·∇ψbar]
     = E[ε (b_c·∇ψbar−hbar_c ubar)] − (1/2) E[ε² ubar].
Here use ∇(h_c²−hbar_c²)/2 and passive integration by parts. The first term is priced by the small **targeted multiplier** and L2 gradient-projection error (Poincare), not by Hölder on unprojected current. Alternatively the quadratic term E[ε ∇ε·∇ψbar] obeys, for any deterministic cap M,
    |E ε∇ε·∇ψbar| ≤ M||ε||₂||∇ε||₂
                    +||ε||₄||∇ε||₄ ||(|∇ψbar|−M)_+||₂.
The tail bound is rigorous if its moments are priced; zeros on a finite sample are not a tail certificate. This replaces a typical error of size ||ε||₄||b_c||₄||∇ψbar||₂ by directly computed small multipliers.

For the residual resolvent η=ψ−ψbar with −Lη=rψ,
    |E[(h_c a−hbar_c abar)·∇η]|
      ≤ ||ε b_c||₂ ||rψ||₂/√λ
        + (||ε hbar_c||₂ + .5||ε||₄²)||rψ||₂.
Indeed use same identity and Cauchy. Each product norm permits cap-pricing: ||ε f||₂ ≤ M||ε||₂+||ε||₄||(|f|−M)_+||₄. This retains the first residual L2 information, rather than multiplying a very coarse entire current-error norm by rψ. It does not price the DE product term automatically. 

Actual independent physical passive n192 seed630: corrected ψbar gradient RMS6.607e−7; max sample3.364e−6; ubar RMS6.662e−6; b_c·∇ψbar RMS8.570e−6; first-targeted multiplier RMS4.115e−5; hbar_c∇ψbar RMS4.285e−6. If the earlier empirical ||∇ε||₂≈.11 were a strict moment bound, the first linear term would be ~4.5e−6 at λ=1, rather than ~1e−4 generic. This is only a feasibility screen: residual and multiplier norms need rigorous μ moment bounds and tails. Static approximate dual term −2.43e−6±1.99e−6 nominal SE is unresolved; noisy integrated identity mean differs only within paired uncertainty. Gradient directional check1.38e−21.

## 4. Fresh physical paired tangent control drastically reduces residual estimator variance

Independent seed629, 192 original physical passive Gibbs starts, two independent inner replicas each +/- antithetic noise, paired .001/.0005 with common OU increments and exact detector elimination. In the physical-minus-OU film statistic, subtract the *first tangent of the same OU trajectory*. For numerical passive trapezoid deformation derivative at ε=0, Z_{n+1}=a Z_n+β[C(U_n)+C(U_{n+1})] with half coefficient β (h-dependent from linear exact OU step). Direct polynomial directional derivative of the detector-averaged witness on OU film is audited against finite difference. The continuum control has exact mean u1; finite h bias priced only by paired diagnostic for now.

Fine level:
- ψ0 residual single-replica RMS3.244e−6, squared conditional cross mean5.580e−12±2.404e−12 nominal SE.
- ψ0+ψ1 with analytic subtraction RMS2.328e−6, cross mean4.787e−13±1.167e−12.
- ψ0+ψ1 with pathwise tangent control RMS3.567e−7, cross mean1.198e−13±9.138e−14. Relative to ψ0, 82.70× reduction in single-replica second moment, 26.31× reduction in cross-product SE. Relative to analytic subtraction, ~42.6× second moment reduction.
- Coarse-to-fine paired cross change −2.033e−15±1.818e−15. Conditional tangent-minus-analytic-u1 cross mean7.20e−14 ±9.11e−13, unresolved, consistent with unbiased continuum control.
These are fresh numerical physical passive diagnostics; even the small residual is not yet a rigorous positive/negative or ≤ threshold confidence result. Stored raw rows, seed and code. The near cancellation is computationally useful; continue from this control, not brute-force full-score Monte Carlo. No change to the fixed observed witness or source.

Next: use improved h/ell physical trial endpoint scores, detector-averaged witness and exact dual/rψ control. For strict physics, price population polynomial moments and actual passive numerical continuum; then separately finite-g remainder and original scale-manifold decision. Do not conflate weak rψ residual with I_A or I_B.
