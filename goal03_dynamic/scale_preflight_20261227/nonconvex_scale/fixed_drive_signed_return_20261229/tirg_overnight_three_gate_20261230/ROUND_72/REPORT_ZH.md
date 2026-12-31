# R72 — 独立共轭场路线的实际四尺度证据与冻结反项渐近极限：可恢复的项目主线

2026-12-31 10:43 Shanghai. Gate D OPEN on original zero-external-field path. No new acquisition, no new physical integration, no time-odd use of the R6 archive, no confirmation. This is an audit of the **already authorized and completed, separate** independent field/mass static calibration, not an acceptance change. It identifies a concrete route to preserve the original scientific objective.

## 1. Original and independent protocols must remain distinct

The independent December 27 protocol froze static mean and length-ratio targets, using no movie arrow objective. Three developmental R3–5 points passed their independent finite-step static equivalence test; independently extrapolated R6 passed **once**, without reading/retuning its outcome. Sources: [protocol](../../field_calibration_20261227/PROTOCOL_ZH.md) (see absolute pinned links below), [R5 freeze](https://github.com/starpacker/TIRG/blob/888ba98013a5bcb6f05fb6670c105c81d9f13ff3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R5_STATIC_PASS_R6_FREEZE_ZH.md), [R6 holdout](https://github.com/starpacker/TIRG/blob/888ba98013a5bcb6f05fb6670c105c81d9f13ff3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R6_SINGLE_STATIC_HOLDOUT_PASS_ZH.md), [frozen candidate input](https://github.com/starpacker/TIRG/blob/888ba98013a5bcb6f05fb6670c105c81d9f13ff3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R6_static_candidate_frozen.json). In the R-based physical convention of R63 (\(X_{\rm phys}=X_{\rm eng}/\sqrt R\), physical s=\(R^2t_{\rm eng}\), \(\tau=r_{\rm eff}/R^2\), external source \(F=H_{\rm eff}/R^{5/2}\)), the actual static validation values are:

|R|actual \(\tau\)|actual physical source F|validated fine \(\xi/L\)|
|---:|---:|---:|---:|
|3|0.161373459|-0.147531517|0.266335719|
|4|-0.004899498|-0.128744244|0.279465469|
|5|-0.079263793|-0.137826434|0.275886234|
|6|-0.116732885|-0.144409362|0.284904020|

Actual length nominal ratio R6/R3 is **2.1394353**, compared with the **1.024–1.030** matched-mass original zero-field R5/R4 ratio after archived noise controls (R65). The different R separations and protocols forbid treating this as a paired comparison or a critical exponent proof. The independent \(\xi/L\) target is deliberately tuned, not a blind measured universality prediction. However R6 is an actual independent extrapolation acceptance, not merely a fitted target.

R6's existing finite-step expanded mean/sqrt(S0) interval [−.07426,.11252] and length interval [.27235,.29746] passed the frozen [.255,.305] length tolerance and ±.15 mean tolerance. These are not rigorous continuum/thermodynamic bounds. Actual field values are clearly nonzero and separated from original F=0.

## 2. Exact limiting values of the frozen Hartree-plus-constant prediction rule

Use the existing frozen candidate rule, not a new fitted model. It selected constant residuals in its original \(\kappa=R/3\) physical convention, \(\beta_r=.0603496142759483\), \(\beta_H=.007938130607005583\). It fixed \(m=9/(2\pi\cdot.280)^2=2.90781458...\), \(K_n=9|n|^2\), \(g_{\rm eff}=.02\kappa^{-1/2}\). Its mathematical predictors for any R are
$$r_{\rm eff}^{\rm pred}(R)=m-\frac{\kappa}{2}\sum_{|n|\le R}\frac1{9|n|^2+m}+\kappa^2\beta_r,$$
$$H_{\rm eff}^{\rm pred}(R)=-.02\kappa^{-1/2}\sum_{|n|\le R}\frac{9|n|^2}{9|n|^2+m}+\kappa^{5/2}\beta_H.$$
The exact discrete sums reproduce R6's already frozen effective values \(-4.202383851257146,-12.734253030522915\) within \(3.0\times10^{-14}\) in direct double arithmetic.

In the R-normalized physical units, the frozen **predictor** (not measured critical manifold) has the exact asymptotic limit
$$\lim_{R\to\infty}\tau^{\rm pred}_R=-2\pi/27+\beta_r/9=-0.2260050542...,$$
$$\lim_{R\to\infty}F^{\rm pred}_R=-.02\sqrt3\,4\pi/3+\beta_H/3^{5/2}=-0.1445947178... .$$
Proof: the lattice sum of \(1/(9|n|^2+m)\) divided by R converges to the unit-ball integral \(4\pi/9\); remove \(|n|\le\varepsilon R\) with shell counts giving \(O(\varepsilon)+O(1/R)\), use ordinary Riemann convergence away from zero, then \(\varepsilon\downarrow0\). The second sum divided by \(R^3\) tends \(4\pi/3\), since the missing \(m\sum 1/(9|n|^2+m)\) is only O(R). No asymptotic closure of the true stochastic invariant measure is assumed.

|R|mode count|predicted physical \(\tau\)|predicted F|
|---:|---:|---:|---:|
|6|925|-0.116732885|-0.144409362|
|7|1419|-0.139557878|-0.140265560|
|8|2109|-0.156245112|-0.140214120|
|12|7153|-0.189280079|-0.141978815|
|16|17077|-0.202469831|-0.143395080|
|24|57777|-0.212842182|-0.144036212|
|32|137065|-0.217073940|-0.144256639|
|48|462781|-0.220660784|-0.144388877|
|64|1097917|-0.222275273|-0.144541108|

R7+ are arithmetic predictions of the earlier frozen rule only, no physics run, no claim that they pass. Critical observation: the predicted limiting **mass** lies within the original searched negative interval [−.234,0], while the required **field along the already tested matched protocol** converges to a substantial nonzero F≈−.1446. This does not prove the true critical point lies there or that no other zero-field critical point exists, but it pinpoints the physically consequential difference in the original mass-only scan. R67/70/71 independently rule out exact microscopic parity, simple constant-center fixes and field/mass Boltzmann reweighting as ways to identify the true critical surface.

## 3. Existing independent time-even camera diagnostics imply nominal physical growth, not just the tuned ratio

The frozen camera comparison records all six pairwise comparisons, three shells, identical engineering sensor noise and independent time-symmetric e-folding estimates; source [comparison JSON](https://github.com/starpacker/TIRG/blob/888ba98013a5bcb6f05fb6670c105c81d9f13ff3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R3_R4_R5_R6_camera_comparison.json) and [R6 report](https://github.com/starpacker/TIRG/blob/888ba98013a5bcb6f05fb6670c105c81d9f13ff3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R3_R4_R5_R6_FROZEN_CLOCK_MATCH_ZH.md). The SNR is signal power divided by fixed noise variance; the time-even clock is estimated by the first e^-1 crossing of the actual autocovariance. For fixed integer shell n, physical Fourier susceptibility equals R² times the engineering signal power; physical clock equals R² times engineering clock. Therefore nominal R6/R3 ratios (not confidence intervals) can be computed **without any arrow statistic**:

|engineering shell K|physical power ratio|log₂ slope|physical e-fold time ratio|log₂ slope|
|---:|---:|---:|---:|---:|
|9|4.045178|2.016203|4.028985|2.010416|
|18|4.034991|2.012565|4.030677|2.011022|
|45|4.010536|2.003795|4.006860|2.002472|

These are around four in both observables, with matched detector SNR and clock ratios varying only a few percent across the four finite scales, unlike the original zero-field positive-mass diagnostics. This is more evidence than length calibration alone, but not a measurement of asymptotic \(\eta,z\). The matching used finite-step, finite-burn observations (some differences exceed nominal 2 SE), and an e-fold time is not a universal dynamic exponent. Do not open R6 time-odd data or claim new critical scaling.

## 4. Most economical scientifically defensible path if the original mass-only route remains unresolved

1. Keep the original zero-field result as an independent conditional R3 \(I_A<I_B\) and publishable symmetry/observability mechanisms if validated. Do not label original Gate D PASS.
2. With explicit user agreement for a distinct physical path, use the *already tested* independent physical field and mass protocol. Before any new acquisition, freeze a genuine static long-wave universality criterion stricter than a fixed ratio: peak width, finite-size scaling of independent connected powers/Binder cumulants/length ratios and independent holdout at new size and at multiple \(L/\xi\), including tests separating first-order finite-volume switching from long-wave criticality. Validate stationary/step errors. The old tolerance ±.15 on normalized mean cannot alone control the residual relevant magnetic scaling field to o(p_R) (see CRITICAL_JP_CALIBRATED_MATCHING_GATE_ZH.md).
3. Only after a true family is independently identified, freeze time scaling and physical magnetic/thermal mixing correction, and audit actual pure \(J^2\) against \(Jp\); the older exact finite-box nonzero pure \(J^2\) results cannot be ignored. Detector dynamic coefficient evidence must be cross-scale and full movie, not per-witness.
4. If true criticality cannot be established economically, retain the fixed-state physical charge-sector observation laws (R53,R69) and investigate their general dynamical prediction/validation; do not present elementary low-SNR moment hierarchy as a new physical universality law. This is a possible separate paper goal, not automatic Nature-level acceptance.

This audit makes existing work reusable rather than discarding it; it has not produced a new physical measurement or changed a gate.
