# R77 — 静态 Jp 代理的精确同噪声控制反转 R76 部分表面负号，R5 仍无稳健下界

2026-12-31 10:58 Shanghai. Original Gate D OPEN. Only the six already authorized unordered R3/R4/R5 independent calibration development snapshots. No new physics integration, no raw chronological order reconstruction, no R6/time-odd/confirmation. This is a useful correction to R76 and specifically an efficient static variance-reduction route, not a proof of Jp dominance.

## 1. Known-expectation reference exactly coupled to the existing acquisition noise

The earlier [static_drift_moment_diagnostic.py](https://github.com/starpacker/TIRG/blob/ad225a59a3baeb04964f10ae1593c2cf04face70/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/static_drift_moment_diagnostic.py) stores 150 static snapshots/chain per resolution (four chains per root), explicitly permuted within each chain by a deterministic separate seed, and retains the identical paired levels. These are not time series for arrow analysis. Using only the archived original random seeds and exact known linear Gaussian reference convolution, not evaluating or evolving the nonlinear physical kernel, form analytical OU reference nonzero modes with precision \(\lambda_n=9|n|^2+m_0,\ m_0=9/(2\pi .28)^2\), exact stationary initial Gaussian and the original fine/coarse nested innovations. The reference is evaluated at the already stored acquisition positions and **the same archive permutation is applied to the reference**, while actual snapshot order remains unchanged. This is static matched-noise control, not raw chronological reconstruction. Hashes of all six original files verified before analysis.

For the 24 ordered cubic-orbit static hidden projections from R76 define \(W^*=X_a\bar X_b^2,Q=X_e X_b,\ M=E\mathrm{Re}(W^*Q), G=E|Q|^2, B=E|W|^2\). Under the centered Gaussian reference, the complex waves a,e,b are distinct nonconjugate, a,e at shell 9 and b at shell 18. Their exact reference means are
$$ (M_{\rm ref},G_{\rm ref},B_{\rm ref})=(0,\ (\lambda_1\lambda_2)^{-1},\ 2/(\lambda_1\lambda_2^2)),\quad\lambda_1=9+m_0,\ \lambda_2=18+m_0.$$
Thus each of the three actual **linear moments** has expectation-preserving control: actual archived sample mean minus paired reference sample mean plus exact reference expectation. Unit coefficients frozen, no tuning on seen signs or reference as physical law. Normalized signed p uses ratio of the controlled moments (not an unbiased ratio or population certificate).

## 2. Result: correcting raw signs substantially improves R3/R4, R5 remains unresolved

Same original roots, fine step (all coarse results retained):
|R|raw signed p|CV signed p|CV root1/root2|CV delete-one range|
|---:|---:|---:|---:|---:|
|3|+.006183|+.004577|+.002364/+.006770|[+.003180,+.006072]|
|4|−.012886|+.005154|+.004152/+.006138|[+.003607,+.006579]|
|5|−.007371|+.001797|+.007412/−.003871|[−.000253,+.003489]|

Raw M recovered independently to rounding \(<10^{-19}\). The chain-level paired reference numerator correlation is .98891/.98086/.98436 (R3/4/5); actual raw chain numerator variance divided by CV numerator variance is **43.55/25.89/11.48**. These are empirical variation estimates, not effective independent sample sizes or population CI. The two R3/R4 CV roots now both positive and all delete-one signs positive; R5 still has opposite roots and a range including zero. Hence the R76 raw apparent negative R4 sign was not robust to the expectation-preserving innovation control. No selection of a positive result from repeated physical runs: identical original archive observations.

As an optional estimator-sensitivity diagnostic, independently fitted leave-one-chain numerator control coefficients would give pooled numerator \(6.99,7.01,.243\) micro-units for R3,4,5 respectively (unit CV numerator \(5.54,6.44,2.28\)); no new R5 sign certificate from such fitting. We retain the fixed unit control as the main result.

## 3. Scientific implication, not an acceptance change

The static overlap estimation obstacle is partly an engineering precision problem that can be reduced **without purchasing many new physical trajectories** if future authorized static pilots preserve matched Gaussian reference innovations. Actual true signed calibrated p and its asymptotic scaling nonetheless remain unresolved at R5+; field leakage, finite burn/step, unknown renormalized operator and the actual dynamic sign/cancellation must also be addressed. In particular R5's remaining uncertainty and the previously proven pure J² competition prevent declaring Jp dominance.

This correction strengthens the case to first solve independent field/mass critical calibration and a cheap static signed-overlap feasibility gate with analytically controlled paired-reference noise, before buying expensive time-arrow KL data. It does not contradict the distinct original R3 fixed-drive conditional signed dynamic result. No physical critical exponent or Gate D acceptance changed.

Recompute from existing raw files: `python audit.py <existing-six-static-archive-directory>`. File hashes checked. Compact summary includes raw, reference and fixed CV chain moments, rootwise, all delete-one ranges, and coarse/fine. No raw snapshots or recovered chronological data committed.
