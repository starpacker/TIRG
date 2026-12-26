# R5 h=0 independent refinement, a stable arbitrary-cutoff kernel, and decision boundary

Original physical external uniform source remains 0. No confirmation data opened; original 123-mode strict ordering and Phase 03 Gate D status unchanged.

## 1. Independent finer best-region refinement

Eight-mass development scan at R=5 (515 modes, κ=5/3) found largest apparent ξ/L=.22060 at r'=-1, whereas original actual strict static ξ/L interval is [.24676185,.31266402]. Freeze that best-region mass independently and refine:
seed202612270597, twelve mixed-sign initial paths, explicit exponential step .001 (earlier .002/.003), burn8/sample12. Actual intended physical zero-source drift unchanged.
- ξ/L=.18572510, chain jackknife nominal SE .00883137. All 12 individual estimates below original lower (max .23684588, min .13131627). Pooled S0=.1606928, S1=.0680394, ratio2.361761.
- Zero-mode chain means 1.704–1.946, all positive after mixed-start burn. Actual source7.49002, cubic skew+0.14179, effective source7.63182. Total-drift residual−.15471 (so do not treat finite-burn result as exact invariant).
- At same r'=-1, earlier independent four-chain .002 estimate .22060. Refined result lower, do not select the larger scan value. Gap of .0610 from original strict lower exceeds six nominal jackknife SE only, not a rigorous confidence or all-mass no-go.
- First-shell e-fold in refined panel .069592 (rescaled), mismatch not resolved. No physical KL inference.

The combination of exact UV-source growth, eight negative development masses and independent best-region refinement is a **credible decision-level concern** about uncalibrated h=0 critical path. It does not prove no matched mass exists, and the step error and nonconvex burn remain caveats. The physical effective source in scale's unrescaled units is approximately R4 4.2711/(4/3)^(5/2)=2.081, localized zero 2.098; R5 7.6065/(5/3)^(5/2)=2.121, now refined 2.128. This suggests a large roughly constant physical offset, not an estimate of the critical counterterm under modified field. 

## 2. Stable arbitrary-cutoff split numerical kernel without weighted Bernstein SDP

The previous R4 fully implicit/trapezoid map needs a quantitative weighted Bernstein for the active derivative. New degree5 numerical SDP attempts C150/250, and scaled C150, did not yield an exact SPD certificate; a negative certificate search is not failure of the inequality. For actual R5 stationary numerical validation, avoid this dependence.

Split true B=B_c+D_a, B_c=−Kx−rx−(u/6)Πx³, D_a=gΠ|∇x|², and D_c=B_c+Qx. With a=e^-Qh, β=(1-a)/Q, c²=(1-a²)/Q, use
    Y=a X+cZ+β D_a(X)+β D_c(Y).
Passive implicit map F=x−β D_c(x) is strongly monotone in β^-1 metric for small h: β^-1F= (β^-1−Q)x−B_c(x), derivative≥β^-1−m+r if Q=K+m. No weighted active Bernstein required. Deterministic row-local residual solve. Preimage mean w=aX+β D_a(X), constant Gaussian covariance; maximal Gaussian coupling uses this mean, independent 10% maximum attempts, no model/source change.

Let W=c^-2, L=β/(1+a). Since w=F(X)+β B(X), direct algebra (all diagonal weights commute) gives
    ||w||_W²−||F(X)||_W²
    =<X,B(X)>−||B_c||_L²−<QX, L B(X)>+||D_a||_L².
Use L≤h/2 and split middle term B=B_c+D_a:
    difference ≤ <X,B>−(1/2)||B_c||_L²+||QX||_L²+(3/2)||D_a||_L².
Actual radial quartic dissipation with c_rad>0 and D_a quadratic, hence for sufficiently small h at fixed finite R, ≤C−c' ||X||⁴ (strict c'>0). At fixed h, F grows at least cubically in weighted norm by <x,β^-1F>≥c||x||⁴, at most cubic; preimage mean w at most quadratic. Gaussian gives exp(s||F||_W) geometric Foster, compact minorization, unique invariant and exponential meeting tail. Approximate row-local residual bounded O(h³), robust to this conclusion. Normalizing W_h=h||F||_W² and repeating previous stationary Gaussian power Lyapunov argument gives **uniform all polynomial moments** for sufficiently small h (same absorption of O(h³) solve residual). One-step weak order1 follows from additive Gaussian small-h expansion, first two moments, polynomial remainder. Exact continuous radial/Harris ergodicity at fixed R permits polynomial-growth Poisson solution, elliptic derivative estimates; invariant weak order1 follows from exact numerical stationarity on Poisson u. No numerical constant priced. This is not the previous second-order scheme; use for scalable independent stationary check at R5. 
Independent numerical algebra audit of identity at R5 r=-1, h=.004, n8 residual2.27e−13, strong monotone α151.045, row single-vs-batch identical. Seed598 n24 first-order split fixed kernel block-lag stationary test running. Full source and seed preserved.

## 3. If separate critical-manifold calibration authorized (not executed)

Keep all h=0 results/negative cases and sealed confirmation. An independent development protocol may tune a uniform physical conjugate field and bare mass (not tune camera I_A/I_B). Starting **candidate** H_phys≈−2.1 from observed old-source diagnostic, not a presumed critical field. Predeclare static ξ/L target and one renormalized odd-direction calibration (e.g. mean-zero or centered skewness-zero; choose and validate independently), measure other odd statistic independently, match τ and SNR only after field/mass. Compare physical H across R and verify convergence/range, do not allow arbitrary per-scale retuning to fake exponent. Adopt original requirement of multiple scales and finite-size controls, separate independent confirmation only after development viability and approval.
