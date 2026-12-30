# Actual filtered-current lower bound from finite original zero-mode autocorrelations
2026-12-30. Real original continuous stationary M1 theorem; development rows below are existing finite-burn simulated summaries, not certified stationarity or population confidence. No new physical trajectories; no confirmation access.

## 1. Exact new resolvent inequality for filtered rather than instantaneous current
Let W=q−m, S=EW², χ=VS, L=−S_op+A_op the actual physical-time generator in its stationary L² space, j=A_op W (actual probability current velocity along q), w=(1−L)^−1 W. Set C_1=E[W w]=∫_0^∞e^{-t}Cov(q(0),q(t))dt. By the invariant Dirichlet form, C_1=||(1+S_op)^1/2 w||². The q gradient is unit, so ⟨W,S_op W⟩=1/V. The resolvent equation tested against W gives
$$
 S=\langle(1+\mathsf S)W,w\rangle+\langle j,w\rangle
 \le\sqrt{(S+V^{-1})C_1}+\langle j,w\rangle.
$$
Importantly the second pairing is with a **future** filter of W, so by stationarity it is exactly the simultaneous pairing of W with the **past** filtered current U_j=∫_0^∞e^{-t}j(s−t)dt. Thus |⟨j,w⟩|≤√(S P(j)), with P(j)=E U_j², not E j². We obtain the actual filtered-power inequality
$$
 \boxed{VP(j)\ \ge\ \chi\left[1-\sqrt{(1+\chi^{-1})\,C_1/S}\right]_+^2.}
$$
This is an adaptation of the worker CURRENT_ZH.md resolvent argument to the signed temporal filter power central to the current growth test. It establishes a quantitative actual lower bound on the **same** P(j) as the static/dynamic equivalence, directly from the original q population autocorrelation. It does not require the density or hidden paths.

## 2. Finite exact-population inputs
For actual normalized c_i=Cov(q(0),q(iδ))/S at original physical lag δ≤π, the worker discrete alias floor identity, using c_i≤1 for the unmeasured tail, gives
$$
 \frac{C_1}{S}\le1-\mathcal D_N,\qquad
 \mathcal D_N=\delta\sum_{i=1}^N e^{-i\delta}(1-c_i).
$$
One way to see this is that the sampled exponential sum is the periodized Lorentzian 1/(1+ω²); the noncentral paired aliases have their minimum sum at folded frequency zero when δ≤π (convexity outside [−π/δ,π/δ]). Subtract that exact minimum, then bound the remaining empirical autocorrelation tail by 1. The population lower current floor becomes
$$
 VP(j)\ge\chi[1-\sqrt{(1+\chi^{-1})(1-\mathcal D_N)}]_+^2.
$$
Positive exactly when D_N>1/(1+χ), for this particular certificate. With simultaneous population χ≥χ_- and c_i≤c_hat_i+ε, replace D_N by D_hat_N−εδΣe^-iδ, and χ by χ_- whenever the robust bracket is positive. Monotonicity follows from the decreasing factor 1+χ^-1 and the increasing outside χ. This specifies the joint statistical resolution needed.

## 3. Reanalysis of existing original development summaries (no new integration)
Input: a27605f168881a6725614e34f54bdbd9035225f5, reports/TIRG_BOUNTY_D-B06_worker/round5/scale/active_calibration.json. Original fixed physical UV scaling; finite burn 4, sample 8, four chains, exponential Euler .006, ACF recorded every two steps. Convert original engineering zero coordinate X→q=X/√R, s=R²t_eng, χ=R² Var X, δ=.012R². Use all 51 reported correlation values; no posthoc rate selection (unit physical filter fixed by the current equivalence). Input subset and deterministic script provided.

|R|τ=r_eng/R²|nominal χ|χ D_N|χ/(1+χ)|conditional VP(j) lower|fixed-χ uniform ACF error tolerance|
|--:|--:|--:|--:|--:|--:|--:|
|3|+.111111|2.68874|.67768|.72890|0|none|
|4|−.15625|3.13296|.79280|.75804|.0001690|.01223|
|4|−.09375|3.49474|.80994|.77752|.0001252|.01023|
|4|−.03125|3.46996|.81042|.77628|.0001402|.01085|
|4|+.03125|3.16608|.79831|.75997|.0002026|.01335|

All four R4 rows (including the three negative masses) nominally cross the original unit-physical-filter threshold, but only by 0.032–0.038 on the χ-scaled bandpass lower, with tolerance about 0.010–0.013 in normalized c_i if χ were known exactly. The ACF rows share development noise/limited duration; they are not independent replicates. The required simultaneous population error bound, true stationarity and continuum discretization certification have **not** been established. Therefore the rigorous population lower remains unassigned. These nominal numbers prove neither current nonzero nor critical scaling, and R is not ξ. They are a useful target-resolution calculation using the exact current-power objective rather than a synthetic OU current substitute.

The prior 512 movie pilot is separate independent conjugate-field calibration, short .016 movies; it cannot replace original negative-mass stationary histories. No extra sampling is authorized or executed. Gate D remains OPEN.
