# Actual fixed-box static correlation length and matched physical cutoff obstruction

Original A/B continuous active steady camera protocol unchanged; no confirmation, no scale-dependent camera KL, no θ or z claim. This step distinguishes genuine matched physical scales from mass perturbations in a fixed artificial truncation.

## 1. Actual original-box independent static ξ/L certificate

Define second-moment correlation length using connected zero-mode variance S0 and first nonzero shell variance S1; in physical box L0=2π/3, ξ/L= sqrt(S0/S1−1)/(2π). Spatial translation/inversion imply all positive first-shell directions have same moment; mean of zero mode is removed (active stationary mean is not zero). This is an independent, exact static definition, not an autocorrelation time or critical exponent.

Re-use original exact ν3 conditional partition proof (adapted Gaussian drift bounds). Integrate the zero-mode marginal weighted by positive/negative centered x−b and (x−b)²; upper cell chord/curvature envelopes, lower from conditional Jensen and explicitly priced radial stabilizer, tails exponential-integrated with origin polynomial. Source active_baseline_xi.py uses the original mpmath interval arithmetic and guard checks. Conditional radial fee <8.964e−14 on |x|≤7. With original Z bounds, ν3 centered mean ∈[−.01695445,.02902959], connected zero variance ∈[.31969296,.36065232]. Anisotropic Talagrand using true D(μ||ν3)≤.000122430 and L=.996 I+.610K gives |sd_μ(X0)−sd_ν3(X0)|≤sqrt(2D/.996). True actual S0∈[.3022081073,.3797304730].

Stronger S_k bound than crude density-radius alone: integration by parts in ν3,
    q_k S_k=1+E_ν3 Re(Y_-k ∂_k H)−E_ν3 Re(Y_-k ∂_k φ).
For k≠0, ν3 potential derivative is exact rank1,2,3 Wick expression. Multiply by one Gaussian Wick leg, enumerate all contractions and conjugate real symmetrization. Gaussian term mean and variance exact rational; transfer Eν3 f∈Eγ f±sqrt(1.156698114261−1) sdγ f. Stabilizer tail by true comparison-density L² and Gaussian exponential moment. Then anisotropic Talagrand on one proper-complex coefficient gives RMS difference ≤sqrt(D/(.996+.610K_k)) (factor two because both ±k). Actual shell brackets:
- K=9: [0.07814409606,0.08878298951]
- K=18: [0.04531677299,0.05005726620]
- K=45: [0.02005082319,0.02165471546].
Exact rational outward shell endpoint receipts, independent 2048-sample direct FFT gradient check of Gaussian means/variances in shell_audit.json (diagnostic, not the exact proof). Combining independent S0,S1 gives **true original active stationary S0/S1∈[3.40389650,4.85936229], ξ/L∈[0.2467618481,0.3126640188]**. This is a useful strict physical static result, not precision sufficient for an actual scale ratio. Previously S1 generic density transfer gave ξ/L∈[.19671,.41582]; shell-specific Stein contraction materially narrows it. No independent dynamic τξ measured yet.

## 2. Explicit prospective matched-scale protocol (development, not frozen acceptance)

Assume normalized spatial Fourier variables with physical-volume noise D_L∝L^-3, original normalized D=1. Increase box L by κ, physical UV cutoff FIXED, so retain angular wavevectors |n|≤3κ (not always 123 modes). Physical wave number k=3n/κ. Rescale time by κ² and field by κ^-1/2, so normalized noise remains sqrt(2); at fixed bare u=1 and g=.02 the standardized drift has
    K0=9|n|², r'=κ² r_bare, u'=κ, g'=.02 κ^(-1/2).
This follows directly from dimensional change of variables; it is a proposed volume-normalization convention for development (must be checked against eventual frozen microscopic convention), not an RG fixed-point/exponent proof. The measured mode integer labels remain fixed; match ξ/L and measure τξ independently before choosing camera frame time/noise. Holding the original 123 retained modes at larger box would change the physical UV cutoff and is not acceptable as evidence of the critical asymptotic.

## 3. Small independent PASSIVE static calibration, important negative result

Use exact FINITE-dimensional passive quartic Gibbs importance weights on dealiased FFT grid, same fixed physical UV rule. Proposal mass from original Hartree solve, 3072 independent Gaussian fields per row, two rows each. Reweight candidate r' with fixed u'=κ, calibrate passive S0/S1 to each independent original passive target (4.41465/4.38930; ξ/L .29410/.29300 within actual active baseline interval, not substitute for active ξ). ESS quoted is diagnostic, importance estimator self-normalized, no strict confidence proof.

κ, retained modes; matched r' in two independent rows, and corresponding bare r:
1,123: 1; 1.
4/3,257: −.24448/−.11578; bare −.13752/−.06513; ESS≈2884.
5/3,515: −2.27617/−2.23479; bare −.81942/−.80452; ESS≈2590.
2,925: −4.60510/−4.09988; bare −1.15127/−1.02497; ESS≈2230.

At r'=0, passive ratios on κ=5/3 are 3.03497/2.88701, on κ=2 2.54791/2.42865; both below the actual active baseline lower3.40390 (indicative only because these larger-scale data are passive and importance-sampled). Negative calibrated mass at κ=4/3 is near noise and not established statistically; larger examples show a strong development signal, not a theorem of no positive-root active matching.

**Crucial structural obstruction**: for any r'<0, the true active DB at zero in uniform Fourier direction is −r'>0. Quartic and quadratic active terms have zero derivative there. Therefore the old global positive one-sided contraction and the associated all-field stationary pullback / unbiased MLMC error theorems proved using original positive mass cannot be transplanted automatically to a matched-cutoff critical path. This is a mathematical obstruction, not just expensive computation. Even a perfected original-box KL estimator would not address this scale issue. At each new cutoff also re-prove the weighted Bernstein/tensor bound or replace it with invariant-state Lyapunov and Harris/local coupling, or use analytical critical theory. No lowered gate, no physical comparison of old and new passive KL, no confirmation.

Next: calibrate actual active ξ and τ at first κ=4/3 development box with explicit scale normalization; address nonconvex near-critical dynamics (not global contraction). Prove suitable ergodicity and valid uncertainty before considering a blind scale panel. Continue the signed observable KL upper effort in parallel within the mathematical workflow; independent static calibration is no substitute for it.
