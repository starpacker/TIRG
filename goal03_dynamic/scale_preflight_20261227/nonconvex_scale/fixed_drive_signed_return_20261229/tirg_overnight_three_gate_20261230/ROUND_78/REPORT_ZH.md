# R78 — 独立校准静态全谱与混合量经精确噪声控制：确认软化趋势，揭示有限尺度近高斯限制

2026-12-31 11:04 Shanghai. Original Gate D OPEN. The same six verified previously authorized **unordered** independently conjugate-field calibrated R3/4/5 static diagnostic roots, not the static acceptance roots. No new physics integration, no raw order restoration, no time-odd/R6/confirmation.

## 1. Exact matched-noise control applies to all static moments

Use the R77 analytical centered Gaussian OU reference \(\lambda_n=9|n|^2+m_0\) constructed from the original archived innovations; apply original snapshot permutation to reference only. For actual linear static statistics subtract the paired reference realization and add its exact expectation. These include \(q^k\) for k≤4 (Gaussian moments 0,σ²,0,3σ⁴ with σ²=1/(Rm0)); all nonzero shell powers \(R^2/\lambda_n\); actual active source \(aG\) with known Gaussian mean; actual spatial cubic average with centered Gaussian mean zero. For energy proxy \(E_k=(P(X-q)^2)_k\), nonzero k fixed, the corresponding exact Gaussian expectations are
$$E_{\rm ref}(\mathrm{Re}\bar X_k E_k)=0,\quad E_{\rm ref}|E_k|^2=2\sum_{p+q=k;\ p,q\ne0}s_p s_q,\quad s_n=\lambda_n^{-1}.$$
These follow from Gaussian pairings, including only retained nonzero legs; no Wick substitution for actual fields. Use the same no-alias FFT as R75. Also control actual complex Fourier-mode fourth moments with exact reference 2s². Distinct chain products for nonlinear moment combinations remove same-chain product bias for a common ensemble mean; finite-burn different-chain ensemble effects remain possible; ratios and nonlinear plug-ins are **not** unbiased estimators or CI. Raw and CV use fixed unit coefficient, same position-level data, no fit chosen after sign.

## 2. Actual static calibration and full-spectrum softening remain after control

Fine diagnostic roots:
|R|raw mean/sd|CV mean/sd|CV ξ/L|raw stationary mean-force residual|CV residual|
|---:|---:|---:|---:|---:|---:|
|3|−.07794|−.03248|.27564|+.005419|+.000746|
|4|−.07970|+.06209|.28155|+.007166|−.000699|
|5|−.25431|−.02554|.28944|+.007587|+.000025|

The exact original mean-force identity residual uses \(F+aEG-\tau Eq-E\int X^3/18\), not an imposed zero; three separately controlled terms bring the diagnostic much closer to zero. Reference-control variance reduction restores the diagnostic R5 mean close to zero without retuning H. The prior independent R3–6 static acceptance remains unchanged, and these separate diagnostic results do not create a new confirmatory pass or stationary invariant certification.

The prior fixed *physical* band [.4,1] inverse-power intercept \(P^{-1}\approx A_R+B_R9\kappa^2\) excludes first shell and q and is measured from all actual nonzero shells in the fixed band. CV fit:
|R|intercept \(A_R\)|slope \(B_R\)|two root intercepts|chain-delete range|
|---:|---:|---:|---:|---:|
|3|.337385996|1.0002672|.339541/.335234|[.335129,.339334]|
|4|.177304949|1.0005180|.179553/.175068|[.175737,.177918]|
|5|.110500551|1.0006166|.109987/.111015|[.109600,.110969]|

Full fixed band fits are much more stable across roots than the raw R75 estimates (.331/.175/.107). The narrower fixed physical [.4,.8] intercepts .337214/.176948/.110434 now agree closely with the wider band. \(R^2 A_R=3.03647,2.83688,2.76251\), roughly the fixed reference m0=2.90781; expectation has not been forced to reference and the finite differences are visible. This verifies actual continued softening on the independently calibrated path outside the tuned first shell. It is still a finite-volume spectral diagnostic, not an asymptotic mass or correlation-length proof. The true original zero-field positive-mass diagnostics must not be mixed with these.

**A critical limitation that raw finite data hid:** zero-mode connected Binder moment proxy (distinct chain products before normalization) raw .04178/.16491/.07179 becomes CV .02645/.02449/.01312, all small. Nonzero single complex mode fourth cumulant proxy at shell n²=1 raw −.00416/.05227/−.00981 becomes .00541/.00756/.00245. The original independently tuned small sizes show nearly linear inverse spectral form and very small non-Gaussian moment strengths. This is consistent with an interacting microscopic generator still in a near-Gaussian finite-size crossover, **not** confirmation of the interacting asymptotic critical fixed point. It makes scale expansion with multiple L/ξ and an independent non-Gaussian criticality check essential; do not fit a Wilson–Fisher exponent from these few sizes. Binder normalization at ξ/L≈.28 is not a measurement at the critical universal aspect-ratio crossing.

## 3. R76 energy proxy sign failure was partly stochastic: stronger actual static spin–quadratic mixing evidence

The normalized signed actual spin–quadratic overlap (R76, zero-mode removed from energy proxy) after applying the exact Gaussian reference control is:
|R|shell n²=1 raw→CV|n²=2 raw→CV|n²=5 raw→CV|
|---:|---:|---:|---:|
|3|+.03886→+.01182|+.01847→+.01329|+.00770→+.01069|
|4|−.01513→+.01479|+.00959→+.01456|+.01381→+.01268|
|5|+.01280→+.01781|+.01016→+.01857|+.02729→+.01693|

All 18 independent root×size×shell controlled point estimates and all corresponding eight delete-one subsets are positive. E.g. first-shell R3 roots .00765/.01596, R4 .00704/.02243, R5 .02655/.00906. This does not certify a true population sign (finite-burn, step, two roots), but gives a much more reliable static signal than the raw signed estimates. It is a bare composite with zero mode removed, **not** a renormalized energy primary, and the increasing raw normalized overlap is not the predicted asymptotic \(p_R\) power. The stricter actual hidden triangular overlap R77 still lacked a robust sign at R5, and static proxies are not full dynamic coefficients. This is an actual useful precision advance for future static tuning, not evidence of Jp dominance over known competing J².

## 4. Scientific decision relevance

Compared with simply scanning original bare mass at zero external field, the already completed independent paired-field path exhibits true archived static softening and source cancellation with a credible static mixing measurement technique. But these finite state observations also reveal a weak non-Gaussian regime and a remaining hidden-triangle precision barrier. Thus even the best recovery path needs a separately authorized, strictly preregistered next-tier criticality investigation, and must pass independently before any costly new time-odd purchase. No original Gate D acceptance change or use of R6 time-odd information.

Recompute `python audit.py <existing-six-unordered-archive-dir>` under the same original file hashes (R75/76/77). RESULT.json is derived statistics only, including all steps, roots, chain deletion, shell averages and both controls. No raw trajectories or reordered movie data are committed.
