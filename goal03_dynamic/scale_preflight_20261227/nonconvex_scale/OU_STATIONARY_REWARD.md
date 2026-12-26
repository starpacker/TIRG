# Stationarity-preserving exact reference OU cancellation

New result for the original active model at the prospective 257-mode scale, same physical r'=-1.25, external field 0 and camera witness forms. All fresh numerical rows use the repaired row-local implicit kernel; no exact continuous calibration, no confirmation, no Gate D.

## 1. Finite-lag identity, no Gaussian approximation to physical stationary law

Let P be any stationary transition with invariant μ, and K be a reversible reference OU transition whose eigenfunctions are f and g with eigenvalues a and b. Assume fg is an eigenfunction of K with eigenvalue ab, as for polynomials on distinct independent reference Fourier modes (including centered powers and harmonic complex powers). Start X~μ, actual Y~P(X), and reference U~K(X), under any common-innovation coupling. Let Δf=f(Y)-f(U), Δg=g(Y)-g(U). Then by stationarity
    (1-ab) μ(fg) = E[f(Y)g(Y)-f(U)g(U)].
For the original edge orientation R=g(X)f(Y)-f(X)g(Y),
    E R = E [ g(X) Δf - f(X) Δg
              + (a-b)/(1-ab) (f(U) Δg + g(U) Δf + Δf Δg) ].
Take real parts as needed. This holds exactly at a fixed step, for arbitrary interacting non-Gaussian μ, and also any finite lag when both transition operators are the lag kernels. It does not assume μ=Gaussian, and its proof needs neither a small active drive nor a stationary reference start. In the physical weak-local-error regime Δ is order h rather than order √h; this removes common OU innovation noise and linear stationary drift components. Independent toy test on a nonreversible two-dimensional stationary Gaussian AR (not the physical model): raw antisymmetric expectation .18945665961945035, OU difference .16172034885356057, stationarity correction .02773631076588979, exact identity residual numerical −6.94e−18.

For fixed camera witness mean only, project the estimator through the finite group of 48 signed coordinate permutations of the physical periodic cubic spherical cutoff; all equivalent orientations have identical expectation by uniqueness and equivariance. Never treat their averaged statistical variance as the actual fixed-camera witness variance, or add new observation channels. Four original A witness means and B original frozen weights [-.1349314762,-.2290604091,-1.0816291703] are used. Centered power shifts are exact stationary nulls; independent additive observation noise terms in mean cancel by stationarity. Frame h=.008 here is a development lag, **not yet matched by independently certified τ**.

## 2. Fresh fixed-kernel independent run

Repaired row-local kernel at h=.008, seed202612270579, 24 independent lag pairs, base k=1.2,m=4. All met before k, but estimator includes rare late meeting corrections in general. Exact OU residual is applied to each outgoing transition, including matched lag correction pairs. Values below are empirical SE over independent rows, not certified confidence bounds or continuum results.

| mean witness | raw fixed SE | OU+orbit SE | variance gain |
|---|---:|---:|---:|
| A resonant quartic | 2.250e-5 | 3.423e-7 | 4319.68 |
| A pair ab | 3.112e-5 | 1.183e-6 | 692.14 |
| A pair ac | 1.979e-5 | 4.291e-7 | 2128.42 |
| A pair bc | 1.070e-5 | 1.785e-7 | 3594.31 |
| B original weighted triad | 4.915e-5 | 1.052e-6 | 2184.11 |

B controlled diagnostic mean +1.110334e-5 (nominal 10.56 empirical SE), much clearer than raw. This is a numerical finite-step witness mean, not a KL lower or physical continuum result. A controlled means +1.67e-8, −5.62e-7, −5.87e-7, −2.96e-7: no compelling signal resolved yet. Raw/controlled mean differences are consistent with raw standard errors. This gives a credible computational route to B and a large reduction of A mean noise; high-precision A information still bottleneck.

## 3. Fresh stationary calibration under repaired row-local kernel

Independent seed202612270577, n32 h=.008, use frozen historical control coefficients (arbitrary fixed coefficients are permitted). All met before k. Raw vs control ratio SE .25330→.08450 (8.98× variance reduction); centered S0 SE .01751→.006416; shell S1 .001713→.0002948. Controlled ξ/L=.260901, inside original true fixed-123-mode ξ/L bracket [.246762,.312664]. This does NOT certify the new active matched scale.

Fresh paired fixed kernels .008/.004 seed202612270578 n16 with exact shared OU innovations, same physical lag. Raw ratios 3.32805 vs3.29246; controlled ratios3.51107 vs3.49277. Paired jackknife ξ/L change −.001863±.004023 raw, −.000921±.004988 controlled. Common-level controls may substantially INCREASE paired difference variance (e.g. second moment by ~100×), despite lowering marginal uncertainty. Keep raw paired level differences; this is an empirical discretization screen, not an upper bound on bias. Both finite h candidate estimates remain near original range. Source and raw paired rows retained.

## 4. Next trial: auxiliary reversible tilted Gibbs reference

A reference can be much closer to active stationary high modes than an OU kernel. This is not a change to the physical h=0 model. Use fixed auxiliary field H=4.2, quartic Gibbs potential, proposal Gaussian mean H/m with m=1.5 and real Fourier covariance 1/(K+m). Exact rejection weight is exp[(m-r)||X||²/2−u∫X⁴/24] divided by cap exp[3(m-r)²/(2u)]; the linear terms cancel and Jensen supplies the envelope. Follow with reversible explicit exponential Gaussian Metropolis proposals; MH ratio includes both actual forward/reverse Gaussian densities. Common innovation with actual active kernel permits subtracting the stationary reference time-odd edge (or its exact OU-cancelled estimator), whose expectation is zero in the ideal sampling law. This preserves active stationary fixed-kernel witness mean; no passive numerical reversibility assumption. Floating arithmetic/reference sample pilot only, not a certificate. Independent seed202612270580 running; reference acceptance 16 from 23552 proposals (4.86 s). Need inspect MALA acceptance and actual variance gain before promoting. No physical external field altered.

### Tilted Gibbs trial outcome (negative)

All 16 active lag pairs met (some after k), auxiliary MH acceptance .866375. Unit coefficient subtracting the reference improved *raw* orbit variance by 1.48–2.63× but worsened all already OU-cancelled orbit rewards, variance gain .0645,.6866,.0889,.0682,.4763. The reference has significant extra rejection noise and imperfect common trajectory alignment, so do not add this unit control to the improved estimator. This negative result does not undermine the exact-zero-mean reference identity or the 692–4320× OU+orbit reductions. A's true continuum signal and both likelihood upper errors remain unestablished. Consider freeze-trained coefficients or Rao–Blackwell over acceptance, but prioritize exact physical-level coupling and stationarity controls over more arbitrary reference tuning.
