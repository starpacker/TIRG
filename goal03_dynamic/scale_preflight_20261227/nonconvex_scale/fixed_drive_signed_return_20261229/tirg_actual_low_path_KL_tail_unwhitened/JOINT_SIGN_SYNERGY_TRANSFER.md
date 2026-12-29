# A complete hidden-row transfer reduces to sign synergy of the actual joint A/B films

This is a new exact alternative to estimating the marked hidden-row regression k_s(X) directly. It covers the **whole A-observed hidden c_B row** (not merely its shared projection). It uses the verified original common-channel coupling and makes the extra sign information assumption explicit. No new simultaneous physical cameras are requested; both marginals remain the frozen original films.

On the same original stationary path and matched shared detector noise, let Y_A,Y_B be the two actual original noisy movies and let Y_q^phys be the B-exclusive raw reading of q=±c_B at the chosen exposure. Let G=σ X_q^phys, F_A=E[G|Y_A], U_B=E[σ|Y_B], U_AB=E[σ|Y_A,Y_B], D=U_AB-U_B. The B-exclusive detector noise is independent of Y_A and labels before readout, so the exact whole-A identity is

F_A = E[σ Y_q^phys|Y_A]
    = E[Y_q^phys U_AB|Y_A]
    = E[Y_q^phys U_B|Y_A] + E[Y_q^phys D|Y_A].              (1)

No Gaussian density derivative and no fake dependence equality. The second term is distinct from the A-only hidden-row residual of WEIGHTED_CONDITIONAL_REPLICA.md; it reduces the physical target to an increment in the bounded **drive sign posterior**. Define the actual joint mark norm p_AB²=E U_AB², p_B²=E U_B². By nested conditional projection, E[D²]=p_AB²-p_B² (exact, nonnegative). Let δ=p_AB²-p_B². For any fixed k>1, using |U_B|<=1, |D|<=2,

||F_A||₂ <= ||Y_q^phys||_{2k} [p_B^{1-1/k} + 2^{1/k} δ^{(1-1/k)/2}].     (2)

Hence if the actual joint sign-observation increment δ<=p_B² xi^{o(1)}, and physical readout fixed moments are subpower, independently finite-power p_B implies ||F_A||₂<=p_B xi^{o(1)}. This would pay the whole actual A-observed hidden c_B row, not just a common projection. It is only sufficient; a large δ does not imply the second term of (1) actually dominates. The static latent Hodge conditional coefficient versus full A-film expectation still needs its temporal conditioning identity. For one-frame A this is the ordinary conditional tower of the static hidden mean and independent detector.

## Exact sign synergy criterion under original Gaussian readout

The only extra observations in the union not already in B are A's exclusive third leg, with actual latent whitened vector X_Aonly and original readout Y_Aonly=X_Aonly+N (true noise independent of Y_B given path). Shared observations are already present; no noise is counted twice. Conditional on original Y_B, use auxiliary U_lambda=lambda X_Aonly+B_lambda (endpoint original exclusive readout, ancillary bridge only). The actual bounded posterior increment satisfies the exact identity

δ = integral_0^1 E ||Cov(σ,X_Aonly |Y_B,U_lambda)||² d lambda.     (3)

This is an observable-channel conditional covariance, not a full-state conditional mark. The weighted replica lemma applies with base S replaced by genuine original Y_B and mark G=σ. Its sufficient pair target is now a regression difference of a bounded sign, not of a potentially large hidden physical coordinate. If one already has a true four-prefix original covariance decomposition, use the appropriate original B→union prefixes and their matched detector law; do not reuse a different common-film conditional covariance.

A itself has exactly zero drive sign posterior under R. Equation (3) is consequently a **synergy** term, which can be nonzero despite A alone carrying no sign information. The joint sign gain cannot be bounded by simply adding the marginal A and B sign strengths. A simple counterexample: σ and independent fair Rademacher X, Y_B=σ X, Y_A=X. Neither alone reveals σ, together they do. This illustrates logical scope, not actual M1. The physical theorem needs (3), its pair bound or another true estimate.

## Original charge/parity selection at the start of this sign increment

The vector C_B(Y_B)=Cov(σ,X_{c_A}|Y_B) is real-analytic at fixed finite box by Gaussian smoothing. Its spatial charge is c_A=2b-a. Under physical R, σ is odd, c_A is even, so this mixed covariance is R-odd, which means it changes sign when all B-exclusive third-leg readings change sign. In its complex Taylor expansion in original B movie coordinates, exponent counts (i,j,k) of a,b,c_B satisfy

i+k=-1, j+k=2, k odd.

Thus (i,j,k)=(-1-k,2-k,k). The minimal total degree |i|+|j|+|k| over odd k is 4, attained at (0,3,-1) and (-2,1,1); monomials such as b³ conjugate(c_B), conjugate(a)² b c_B (arbitrary allowed time indices). All degrees below 4 vanish identically. This is the true noisy conditional covariance at lambda=0 in (3), not a static unconditional latent covariance. At higher lambda actual A-exclusive readouts add the c_A charge, and even amplitude-feedback terms must be retained. The B sign posterior U_B has neutral charge and R-odd parity, so its lowest allowed degree is 3 (a b conjugate(c_B) and conjugate). These local selection orders illustrate a possible extra suppression of sign synergy relative to p_B, but finite physical detector SNR/amplitudes and uniform critical coefficients are not controlled by the Taylor origin alone.

An alternate physical attack is to approximate A-exclusive latent signal by a verified B-visible parity-even conditional proxy plus a centered residual, then use actual relative Gaussian marked derivative bounds on the proxy and true conditional replica/innovation estimate on the residual. The proxy must be independently validated under the original sign arms; a drive-dependent sigma times odd proxy can introduce an unmarked term and must not be counted as p_B-small automatically. This is offered as a focused B03/B06 interface, not a claimed solution of B02/B04 or a new experiment.

All conditions use true original noisy detector, fixed drive/clock, no new physical trajectories/confirmation. Gate D remains OPEN.
