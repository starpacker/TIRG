# Relative marginal Fisher via conditional score transport, not false data processing

Companion to STATIC_MARGINAL_HODGE.md. This gives a precise sufficient condition for the missing marginal Fisher correction in the true low Hodge payment.

For the actual stationary rho(z,u)=rho_L(z)mu_z(u), define the conditional low score s_i^c=partial_{z_i} log mu_z(u). It has zero mu_z mean. Suppose a real hidden vector transport field A_i(z,u) satisfies, in actual weak stationary conditional law,

partial_{z_i} mu_z = div_u(mu_z A_i), equivalently s_i^c=mu_z^-1 div_u(mu_z A_i).      (T)

This is the continuity equation for the family of conditional hidden laws, with the sign displayed. It is an actual conditional Stein/divergence equation; choosing a passive trial A is allowed only with its actual residual retained. It involves a static conditional law (not causal filter), which is a separate object from B02 active conditional mean innovations.

Given a true full conditional bridge density sigma_t and low marginal eta_t, let d=grad log(sigma_t/rho) full relative score. The marginal derivative identity is

grad log(eta_t/rho_L) = E_sigma[d_z+s^c|z].

By (T), conditional integration by parts at each z gives
E_sigma[s_i^c|z]= -E_sigma[A_i·d_u|z],
because sigma_t(u|z)/mu_z(u) is the conditional density ratio, with u gradient d_u. Hence if A has the A_i as rows,

grad log(eta_t/rho_L)=E_sigma[d_z-A d_u|z].                 (F)

For any uniformly bounded operator A, ||A||_op≤K, conditional Jensen and the block matrix [I,-A] yield

int eta_t |grad log(eta_t/rho_L)|² <= (1+K²) int sigma_t |d|².

Uniform true F_low(y)≤4(1+K²) S_+(y) then follows from the already established full bridge Fisher energy. Thus if K=xi^{o(1)}, the bounded static marginal Hodge primitive from STATIC_MARGINAL_HODGE.md can be paid at the original KL tail subpower cost even with curved and strongly coupled reference. This recovers the ordinary product-reference contraction when A=0. If only a trial satisfies (T) up to a residual s^c-mu_z^-1 div(mu_z A_trial), then (F) has the exact added E_sigma[residual|z]; it cannot be silently omitted. With unbounded A one needs the corresponding original-mark-weighted conditional gradient energy.

## A constructive divergence certificate

If the actual conditional family admits a differentiable transport flow u=T_z(w) from a base law, its physical parameter velocity V_i(u)=partial_{z_i}T_z(T_z^-1u) satisfies partial_z mu_z=-div(mu_z V_i); take A_i=-V_i. This connects the required norm to a real sensitivity of the hidden conditional law, not a formal score norm. Another option is solve -mu_z^-1 div(mu_z grad q_i)=s_i^c in the mean-zero conditional weighted space and set A_i=-grad q_i. Conditional Poincare controls its L² energy, but does not by itself bound its pointwise operator or the required bridge-reweighted energy. A true proof must address this additional step.

For a coupled Gaussian conditional family U|Z=z~N(Bz,C) with constant positive C, the exact choice A=-B^T in row convention (row i is minus column i of B) is constant. Then (F) reads E[d_z+B^T d_u|z]. For a shifted tilt exp(t·u) the full relative score is (0,t), whereas marginal relative score is B^T t; it can be arbitrarily amplified at fixed full score by large B. This gives an explicit counterexample to marginal relative Fisher contraction with constant 1 for a coupled reference. The factor 1+||B||² is the correct norm bound. This Gaussian example is diagnostic, not M1.

## Actual physical realization and limitation

In M1 the relevant conditional hidden variables and score differences are those of the true stationary active density, with selected low modes fixed. The actual thin-shell contraction and moment proofs do not automatically solve (T), especially for all complement modes, and the true `A` may contain high/low correlations. It is now possible to state exactly what to certify for the static part, and where to retain the weighted hidden residual. If using decomposed nested shells, their conditional transports must telescope for the true full conditional family; merely replacing each by a passive Gibbs minimizer is insufficient. Moreover paying F_low does not solve the non-gradient reached innovation or actual dynamic two-filter memory; these remain independent in STATIC_MARGINAL_HODGE.md. No new physics, no Gate D pass.

