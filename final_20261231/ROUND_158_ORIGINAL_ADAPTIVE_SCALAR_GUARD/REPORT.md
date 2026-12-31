# R158 — Original deep-mass low-form diagnostic on adaptive global scalar trial profiles: no failure found in 72 development splits

31 December 2026. **No physical integrations, no new experiments and no confirmation reads.** Use the already authorized static original zero-field R4/R5 archives of 30 December, their immutable R122 raw hashes, and R153's analytical bounded low restoring potential. This is a retrospective statistical/numerical diagnostic in an explicitly small trial class, not a true invariant-law certificate, blind gate or proof of shifted criticality.

## 1. Trial class and genuine form inequalities

Use the fixed R156 retrospective analytical parameters s=.095, cutoff k_c=.8, b=.1, reserve=.05, ε=.5. Let β be the archive's original fixed mass magnitude. The R153 sufficient low form for state-adaptive l, restricted to the uniform spatial row with a scalar coefficient a(q,z), has exact state derivative cost

    D E [ a_q² + 4q a_q a_z + 4z a_z² ],
    q=∫X, z=∫X², D=R^-3,

since ∇_X q=e0 and ∇_X z=2X. The physical spatial gradient of this row vanishes. The expression is nonnegative pointwise, since z≥q². For a single archived full-state spatial moment record (z,Q,G), Q=∫X⁴ and G=∫|∇X|², the R153 bounded potential averaged over the box obeys the deterministic bounds

    L = A_0 α z²/(A_0 z+α Q)
      ≤ ∫ W_eff(X) dy
      ≤ A_0 [α z+γ(1−ε)G]/[A_0+α z+γ(1−ε)G] = U.

The lower is exact size-biased Cauchy (drop nonnegative gradient part), upper is concavity Jensen. These hold for each actual field; R122 raw Q was reconstructed from q⁴+6q² A+4q C+D4, not using high-mode phase snapshots. The source column Z records true field second moment; G is physical gradient power. Script checks Q≥z² and z≥q² at every input record. All evaluations use R4/R5 original static development only, not the independent field calibration or sealed confirmation.

Thus the empirical Rayleigh quotient for a(q,z)e0 is bracketed by two quadratic forms using sample averages of a² L or a² U plus the exact state derivative expression, divided by sample E a². For known true stationary moments this would bound the form on the same profile class; here finite initialization, discretization, autocorrelation and population errors are not certified.

## 2. Retrospective family and development splits

Use monomials in standardized q,z with total degree ≤4 (15 basis functions including constant). Standardize using only the selected training chains. For each of all six choices of two of the four independent development chains as training, fit the least empirical generalized eigenform of the lower matrix, and separately of the upper matrix. Freeze the fitted coefficient vectors and evaluate both lower/upper forms on the complementary two development chains. Repeat for both coarse/fine archive step sizes, four original masses at R4 and two at R5 (12 settings ×6 splits =72). The within-chain records are not treated as independent, and no CLT/CI is manufactured. The basis and parameter choice are retrospective; complementary-chain evaluation is development diagnostics, **not** the original preregistered or untouched confirmation.

## 3. Results

Minimum over all six splits of the lower-form eigenvalue on training and of the lower-form evaluation on complementary chains of each frozen **lower-trained** coefficient vector (fine-step archive):

| R | β | minimum training lower | minimum complementary-chain lower | minimum training margin |
|---:|---:|---:|---:|---:|
|4|.234|.234289|.235790|.000289|
|4|.200|.208043|.209906|.008043|
|4|.175|.189899|.191873|.014899|
|4|.15625|.177375|.179295|.021125|
|5|.234|.237385|.238761|.003385|
|5|.15625|.180910|.183313|.024660|

Across **all** coarse and fine settings, 72/72 empirical training lower matrices over this basis have least reported value greater than β; 72/72 frozen lower-trained complementary-chain lower evaluations also exceed β. Upper-trained frozen evaluations' lower form likewise stay nominally above β in all 72 cases. The most marginal training case is R4 β=.234 coarse, .23406230 (margin only .00006230); finite statistical/systematic error could readily overturn it. Do **not** characterize this as a robust PASS.

Independent direct-SVD whitening and ordinary symmetric generalized mass-eigen analysis agree in the training eigenvalues to maximum absolute 3.1×10^-14. Every basis had rank 15 at the chosen threshold. Raw standardized monomial condition numbers were sometimes very large (up to ~7.8×10^9 in mass-matrix ratio), so the direct SVD method is preserved and its low numerical discrepancy checked. The compact JSON records both raw result hashes, source file hashes, scaling, coefficients, numerical rank, all 72 split evaluations and cross-method check. No raw data was newly uploaded.

## 4. What it constrains and what it does not

In the original already archived finite R4/R5 configurations, the least-cost global state-adaptive scalar tangent tested through q and z is not an evident counterexample to R153's positive-restoration criterion, including the deep candidates. This adds information beyond the deterministic scalar margin R156. The tiny margin at the deepest R4 case and the larger margins at R5 are useful diagnostics for prioritizing the low sector, not asymptotic evidence.

This trial class omits spatially varying low profiles and dependence on all additional state variables. Sample moments are not exact stationary law; R→∞, true optimized low form, localization of the actual tangent, and rare events outside the observed configurations are all unclosed. No inference about existence or absence of the real deep shifted critical point can be made from this test family. Original Gate D remains INCONCLUSIVE / NOT PASSED.

## 5. Reproduce

Run audit.py and audit_svd.py from a local workspace containing the two exact previously authorized data directories first_gate_R4_static_preflight_raw_20261230 and first_gate_R5_matched_raw_20261230. The scripts only load/static-average the NPZ and use NumPy/SciPy algebra; there is no time step or new draw. The raw input SHA-256 is recorded for each R in COMPACT_RESULT.json and must match the historical R122 source. The full reported JSONs were produced locally and their SHA-256 receipts are in the compact results. Numeric linear algebra version changes can alter the final bits; the key comparison is positive margins in this restricted empirical basis, not a numerical claim about the true population.
