# R79 — 真实校准静态谱支持近高斯有限尺度；Ginzburg 预算诊断避免继续盲扩张

2026-12-31 11:05 Shanghai. Gate D remains OPEN. No new integrations, physical acquisition, confirmation or protocol change. A quantitative *planning diagnostic* based on the original bare quartic coefficient and an explicit Gaussian comparison, not a theorem of the actual interacting critical crossover or its location.

## 1. Static actual spectrum already measured

From R78 all-shell true static common-noise-controlled engineering power \(\widehat S_n=P_R(n/R)/R^2\), form the nonzero-mode covariance bubble proxy
$$B_R^{\rm data}=\sum_{n\ne0}\widehat S_n^2,\qquad \mathcal G_R^{\rm data}=(R/2)B_R^{\rm data}.$$
The actual spectra enter, not Gaussian replacements; this is **a product of power estimates**, not an estimate of a true connected 1PI vertex or an unbiased loop estimator. A physical interacting vertex would also require higher cumulants and active conditional law.

|R|nominal B_data|nominal G_data|controlled q Binder|dimensionless Binder coupling \(3U_4/(\xi/L)^3\)|
|---:|---:|---:|---:|---:|
|3|.10548824|.15823236|.02644661|3.78834|
|4|.11849003|.23698006|.02449245|3.29224|
|5|.12717439|.31793597|.01311649|1.62282|

Neither the Binder coupling nor the actual static spectra at these small sizes certify asymptotic interacting Wilson–Fisher physics. Ratios are nominal from finite-step/burn diagnostic records. A fixed value of \(\xi/L\approx.28\) at different R is not itself a universality-class measurement.

## 2. Explicit Gaussian-loop benchmark calibrated to the *already frozen* length ratio

The engineering quartic term in the passive potential is \(u_R\int X^4/24\), \(u_R=R/3\), and the frozen Hartree reference \(m_0=9/(2\pi\cdot.28)^2\). In a **Gaussian high-field comparison only**, integrate the nonzero Fourier waves at a fixed constant q:
$$\Delta U_0(q)=\tfrac12\sum_{0<|n|\le R}\log\!\left(1+\frac{u_R q^2}{2(9|n|^2+m_0)}\right).$$
Its exact Taylor coefficient at q⁴ is \(-u_R^2\sum_n(9|n|^2+m_0)^{-2}/16\). Relative to the original bare quartic q⁴ coefficient \(u_R/24\), its magnitude is
$$\mathcal G_R^{\rm G}=\frac{3u_R}{2}\sum_{0<|n|\le R}(9|n|^2+m_0)^{-2}=\frac R2\sum_{0<|n|\le R}(9|n|^2+m_0)^{-2}.$$
This is exact for the declared comparison expansion, not evaluated at new actual states. High-high nonlinear interactions, active terms and actual RG corrections are not included. It is not a physical renormalized negative quartic coefficient when ≥1; that is precisely where the comparison ceases to be perturbatively credible. The data-based proxy at R3/4/5 (.158/.237/.318) is very close to Gaussian comparison (.160/.235/.313), quantitatively consistent with the near-Gaussian regime R78 found.

|R|real retained Fourier modes|target physical ξ≈2πR×.28 (not measured)|Gaussian loop ratio|mode count relative to R6|
|---:|---:|---:|---:|---:|
|3|123|5.28|0.1604|0.13|
|4|257|7.04|0.2350|0.28|
|5|515|8.80|0.3133|0.56|
|6|925|10.56|0.3922|1.00|
|8|2109|14.07|0.5472|2.28|
|10|4169|17.59|0.7037|4.51|
|12|7153|21.11|0.8597|7.73|
|14|11513|24.63|1.0163|12.45|
|16|17077|28.15|1.1723|18.46|
|20|33401|35.19|1.4848|36.11|
|24|57777|42.22|1.7973|62.46|
|32|137065|56.30|2.4223|148.18|

This suggests the actual resource issue: previously completed R3–6 correspond to comparison strength .16–.39. In this diagnostic the first integer size where the correction reaches unity is R14 (R13 is still less than one). That is a **planning warning** of a likely crossover at much larger scales than the present boxes; not a proof the true interacting system crosses at R14 or becomes critical. The target ξ span of R3→R6 is only factor2; one decade from R3 would require about R30 if target ratio held, and cannot reasonably be inferred from current finite-size fits.

## 3. Budget implication and efficient decision gate

A snapshot/mode step at R8 has 2.28 times and at R12 7.73 times the mode count of R6. R16 reaches 18.46 times and R32 148.18 times, before FFT log factors, implicit solver costs and independent chains. Real runtimes need measured pilot; do not multiply mode ratios by an invented throughput. Spending on accurate original-box KL or on new expensive R16+ movies without verifying **independent static field/length scaling and actual mixing** is poorly targeted.

A staged alternative on the separately calibrated field/mass path could first utilize the prior frozen predictor at a moderately larger size and the precise static controls of R77–78, then check actual finite-size convergence, nonlinear critical diagnostics, and mixing. Only if those are favorable should the scale range expand toward genuinely interacting behavior. Prior frozen [independent static five-arm Jacobian audit](https://github.com/starpacker/TIRG/blob/25516623e2dcf87362eb6deaccac53281e2723fa/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/fn_field_static_calibration_jacobian/STATIC_FIVE_ARM_JACOBIAN_DIAGNOSTIC_ZH.md) found all old numerical field/mass local secant determinants and delete-one determinants negative, useful developmental calibration starting information, not actual uniform response invertibility. No new physical step is approved here. The original Gate D criteria (five lengths, multiple sizes/ξ, independent clocks, two positive distinct information exponents and real singular background audit, held-out tests) must remain intact.
