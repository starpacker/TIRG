# Distinguish sharp-cutoff cusp length from a genuine soft-mode scale

The collaborating B06 thread reports a proof in a sufficiently large fixed positive bare-mass region that original continuous active M1 has S_0-S_e proportional to delta^6/R and a low-frequency |q| cusp, hence conventional xi_2nd ~ sqrt(R) while relaxation remains O(1). At this writing that new proof is not yet verified as an immutable remote commit by this root; the following independent diagnostic does not assume it as an established negative-mass result.

## 1. Exact consequence if a nonzero low-frequency cusp exists

Let physical static structure function C_hat(k) be normalized per physical volume, so that S_k=C_hat(k)/L³ in the usual Fourier convention. For a genuine massive thermodynamic low-frequency branch with C_hat(0)>0 and isotropic expansion

C_hat(k)=C_hat(0)-c |k|+O(|k|^{1+epsilon}), c>0,

the frozen second-moment definition gives xi_2nd²=(S0/S_{k1}-1)/|k1|² ~ c/[C_hat(0)|k1|], i.e. xi_2nd~sqrt(L), independently of any dynamical slow mode. A uniform gap and such a cusp are compatible. This is not the global-zero-mode-only anomaly example from the earlier note: this is a real nonanalytic spectrum in a massive path.

Introduce a smooth compact radial chi equal one near physical k=0 (analysis only, same S0 and first shell for large L). In standard inverse Fourier convention (2pi)^-3, the cusp term -c |k| chi(k) contributes +c/(pi² |x|^4) at large separation, up to faster decaying terms for the smooth cutoff remainder. Indeed the uncut homogeneous distribution |k| has inverse Fourier transform -(pi^-2)|x|^-4 for x≠0, from the radial Abel integral int_0^infty k² sin(kr) dk=-2/r³. Cutting off smoothly away from origin leaves the leading origin singularity unchanged; repeated integration by parts prices the smooth away-origin terms. This calculation is for the isolated cusp; a true full remainder needs sufficient higher regularity to conclude the entire long-distance tail is given by this term. Thus the absolute second spatial moment of the isolated positive cusp tail grows linearly in L, exactly explaining the sqrt(L) apparent second-moment length even with fixed mass. It also explains why absolute second spatial moments of the smoothed covariance need not be uniformly bounded in the real sharp-cutoff model.

For the original fixed engineering frame gap, physical frame time scales as R². If xi_2nd~R^1/2 but physical relaxation is O(1), then frame gap/relaxation diverges even though xi does. Treating R~xi or fitting a critical z from this trajectory would be invalid. The physical critical gate must still independently verify genuine slow relaxation, low-frequency fixed-point scaling and finite-power direction signal. No change to frozen acceptance.

## 2. Finite shell diagnostic that separates linear and quadratic dispersion

Within any single true box define U(k)=1/S_k (common Fourier normalization; only ratios are required) and D(k)=U(k)-U(0). For two strictly positive physical radii s<t, a pure linear cusp U0+c|k| predicts D(t)/D(s)=t/s, while a pure analytic quadratic U0+d|k|² predicts (t/s)². In a local two-term expansion U0+c|k|+d |k|²+o(k²), a compensated estimate of the quadratic term is
d_hat=[D(t)/t-D(s)/s]/(t-s),
and c_hat=[t D(s)/s-s D(t)/t]/(t-s).
For two increasingly small shells of fixed ratio and a remainder o(k²), d_hat→d and c_hat→c. If there is a k² log k or higher nonanalytic correction, this diagnostic must retain the actual remainder and is not a substitute for a genuine critical scaling fit. E.g. t=2s, [U(2s)-2U(s)+U0]/(2s²) cancels the cusp exactly for this two-term form. The inferred analytic curvature length d/U0 is only a diagnostic distinct from frozen xi_2nd.

## 3. Actual original R3 diagnostic using existing strict static shell intervals

Use the same inherited original zero-field S0,S9,S18,S45 intervals in SHELL_REPORT.md. This is **R3 actual** under their earlier stationary/comparison conditions, with κ=1; no new averages, trajectories, or transfer from the large-positive-mass reported theorem. Exact rational interval arithmetic, with outward sqrt for the radii:

| K pair | actual D(t)/D(s) | pure linear | pure quadratic |
|---|---:|---:|---:|
| 9,18 | [1.78991,2.25448] | 1.41421 | 2 |
| 9,45 | [4.60363,5.48031] | 2.23607 | 5 |
| 18,45 | [2.20600,2.83414] | 1.58114 | 2.5 |

**All three finite shell ratios rule out a pure linear inverse-spectrum dispersion across the chosen pairs and are compatible with a quadratic one.** This does not rule out a smaller nonzero |k| coefficient near k=0 or a crossover at R beyond the original box; finite R3 radii are not asymptotically small, and the reported positive-mass theorem concerns a different mass window. It is a useful independent check that the known original R3 static interval is not already described by a pure linear cusp over its observed shell range.

For illustration, if the two-term model were exact on shells 0,9,45, the interval yields c∈[-.417843,.363673] and d∈[.913472,1.097051]. Zero cusp lies inside, and substantial nonzero cusp coefficients are not excluded. This is a finite shell interpolation, not an assertion the true spectrum has only two terms. Reproduce with `node cusp_check.mjs`, exactly the previously published original R3 interval inputs.

## 4. What to do with the positive-mass result

Retain two separate physical questions: whether conventional xi_2nd diverges (possibly from sharp cutoff), and whether a genuine dynamical critical scale with finite-power arrow signal exists. The missing negative-mass feedback B0 versus Lambda and original critical clock cannot be settled by the reported positive-mass cusp. A practical analysis-only check with multiple small physical momenta and at least two independently matched sizes is the sign of the residual slope after canceling the linear cusp, plus true nonzero-shell relaxation; this should be treated as a diagnostic, not a new requirement overriding the frozen roadmap.

No new acquisitions, no change of detector or acceptance; Gate D OPEN.
