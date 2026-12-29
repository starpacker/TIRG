# Resolve which slow neutral modes can inflate continuous detection cost

This narrows the one-source bound from SYMMETRIC_SOURCE_CANCELLATION.md to its genuinely slow neutral part, and identifies separately the observed rare direction weight and an actual hidden posterior covariance. It does not assume a low-mode spectral gap or claim the remaining covariance is small.

## 1. Spectral cut with no global gap

Use the true symmetric block operator K=I-(P+P*)/2 and centered invariant source c=a+b, same original symmetric mathematical boundaries, h=.004, five physical observations per block, no restart. Its spectral measure is nonnegative, bounded by 2. Let Pi_delta denote the orthogonal spectral projection on [0,delta) within the translation-invariant, inversion-even, centered Hilbert subspace established earlier. Then

B_n(c)²=<c,(K+1/n)^-1 c>
 <= n ||Pi_delta c||² + delta^-1 ||(I-Pi_delta)c||²
 <= n ||Pi_delta c||² + 4 H/delta.                        (1)

The last uses ||a||,||b||<=sqrt(H). This is an exact finite-box statement even for nonreversible/non-normal P. If H has an independently certified finite-power lower bound and delta=xi^{-o(1)} (or a family of cuts xi^{-epsilon} for every fixed epsilon>0), then a clean sufficient condition is ||Pi_delta c||=o(H), which gives the continuous sufficient detection cost at n≈H^-1 xi^{o(1)}. It is not necessary to pay an inverse on all slow modes individually. This detects exactly whether the slow neutral sector carries a large common-source overlap.

For fixed epsilon bounds, carefully quantify the subpower statement: if for every epsilon>0 at delta=xi^{-epsilon} one has ||Pi_delta c||<=C_epsilon H xi^{epsilon}, choose n≈H^-1 xi^{4epsilon}; (1) alone gives B_n² up to nH² xi^{2epsilon}, which grows proportionally to n and does not give decreasing Chebyshev error from this crude estimate. Therefore to obtain a fixed small error with that bound, either (i) pay the slow inverse directly, (ii) prove ||Pi_delta c||=o(H) so the slow contribution to error is o(1), or (iii) use a split at an n-dependent scale with sharper resolved covariance. Merely ||Pi_delta c||<=H xi^{o(1)} is not by itself enough for an arbitrary fixed error because the unresolved static source may stay coherent over the entire target record. In particular if ||Pi_delta c||<=κ H with κ sufficiently small (relative to target eta), (1) and the existing variance bound give fixed error at n=O_eta(H^-1 delta^-1), with the static term 9κ²/4 independent of n (the two terms can be bounded with a fixed factor 2). A proof of the original B_n condition has no such caveat; this caveat concerns only replacing it by cruder spectral mass estimates.

## 2. Exact projection formula at the *original* movie

Let M be the equally weighted mixture of the two true forward/reverse stationary physical joint laws on a single block, including both hidden boundary states and the original noisy movie Y. Let sigma label direction, w(Y)=E_M[sigma|Y] the original observed witness. For a centered invariant real state test v, let F=v(Z_0)+v(Z_T), Fbar(Y)=E_M[F|Y]. Time reversal exchanges endpoints and direction, so F is time-even, w time-odd. The true mean of F under either arm is zero. By the very definition of c,

<c,v> = E_+[w F]
       = E_M[sigma w F]
       = E_M[w² Fbar(Y)] + E_M[w Cov_M(sigma,F|Y)].       (2)

This is exact. The second term is not automatically zero; F is a true unobserved state test even though Fbar is observable. It is precisely the hidden direction coupling left after the genuine noisy movie cut. The first term is a rare observed-direction weight, not the absolute mean of w. Since ||Fbar||_p<=2||v||_{L^p(mu)}, for any fixed p>=2,

|<c,v>| <= 2 H^{1-1/p} ||v||_{p,mu}
           + sqrt(H) ||Cov_M(sigma,F|Y)||_{2,M}.          (3)

No exponential moments or pointwise lower density estimate. Derivation: use w²≤1 and Holder, then Cauchy on the second term. This bound remains valid for arbitrary extremely rare saturated observed posterior. It separates two different sources; do not take individual unsigned endpoint estimates and lose the reversal-specific w² structure.

An equivalent residual decomposition is to test F against an arbitrary *time-even original-film statistic* f_Y. The exact hidden term is unchanged by subtracting f_Y inside Cov, and is bounded by ||F-f_Y||₂ under M (conditional σ variance<=1). This gives a route when the genuinely slow static test is almost observable through the original noisy camera. If the slow field is unobserved, the true covariance term needs a physical signed estimate.

## 3. Independent physical routes and limitation

- If the fast neutral sector has no small spectral eigenvalues at the desired cut, (1) pays it from H directly. For slow sector, (2) and (3) turn the source into rare true observed weights plus genuine hidden covariance; both against the *same* slow direction.
- Uniform fixed-order moment bounds for unit slow test vectors could make the first term H xi^{o(1)} for finite-power H, but do not make it o(H). To obtain a sufficiently small slow projection or pay its inverse, exploit that Fbar is centered and the weight w² nearly orthogonal to this slow sector, or resolve the actual slow spectral measure rather than assign all slow weight the worst n.
- A candidate exact obstruction is a slowly switching invariant macrostate whose direction witness strength w² is highly state-dependent. Then even if hidden covariance vanishes, E_M[w² Fbar] may create a static coherent c. This explains why the one-block H and ordinary time relaxation need not determine continuous detection by themselves, and why simply asserting p_B or a camera overlap solves B07 is insufficient.
- Conversely c=0 if both terms cancel or vanish for every slow test. This does not require small each a,b. At fixed physical drive the cancellation must be shown in the real M1 invariant sector, using actual projector/weighted conditional proofs or independently measured slow mode response. No such proof is claimed here.

No additional physical data, no confirmation, same original model and clock. This is a sharper target and explicit caution on the crude slow spectral bound, not a Gate D pass.
