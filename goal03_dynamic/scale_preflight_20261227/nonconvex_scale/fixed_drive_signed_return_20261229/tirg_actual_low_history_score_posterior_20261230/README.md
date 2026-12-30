# First gate: exact endogenous low-history feedback identity and posterior innovation/path control

2026-12-30. Original continuous zero-field fixed-drive M1. Pure analytical work. No additional integration or confirmation access. This identifies the remaining conditional-feedback term rigorously rather than treating the already verified direct high response as the entire stationary feedback. It also strengthens actual mesoscopic-shell posterior concentration from endpoint to path and obtains a rank-dependent information bound for the full joint high posterior.

## 1. Same-complement causal shift and the actual marginal derivative

Use q0=2/V for noise strength (q denotes observed zero mode). Let H be the original high union of radii >=beta, L its complement containing q. From 826822c, the actual high causal map for prescribed L and high driving noise has a common metric contraction, independent of the full background; retained high state solution exists globally on finite intervals.

On [-T,0] keep the initial full field and all high Brownian innovations fixed. Prescribe a deterministic differentiable low displacement l(t)=theta(t)e0 with theta(-T)=0, theta(0)=1; other low coordinates unchanged. One may ramp from zero near -T then hold at one. For the actual high trajectory the derivative w solves
    dot w=P_H Db(psi)(l+w), w(-T)=0.
Let v=l+w, u_l=dot l - P_L Db(psi)v. This is the true same-complement tangent, evaluated along the actual endogenous stationary path; w is adapted. Perturb each actual path by shifting L by epsilon l and following the high equation with the SAME innovations. The perturbed path changes only the low noise drift relative to the original full law. Localized Girsanov thus gives for smooth endpoint test A the exact weak derivative
    E[D A(psi_0) v_0] = E[A(psi_0) S_l],
    S_l = q0^(-1/2) integral_{-T}^0 u_l dot dW_L.
There is no high-noise correction. At fixed finite R these derivatives can first be stopped on a bounded full-field ball and then localized; common metric high response and actual all-order global norm moments suffice for fixed-R integrability on finite T. No uniform-in-R unproved derivative moment is assumed. Equivalently, in the auxiliary Euler path parametrization low history is translated by theta, with fixed initial state and high innovations and unit low-path Jacobian; the likelihood derivative yields the same sign. For a full endpoint shift A=phi(q), D A v=phi'(q), so E[S_l|q]= -p'(q)/p(q), the actual scalar marginal negative score.

Take A=phi(q)b_q. Let g(q)=E[b_q|q], the actual stationary conditional zero-mode drift. Integration by parts in q (or weak distributional interpretation) gives
    E[phi'(q) b_q + phi(q) Db_q v_0]=E[phi(q)b_q S_l],
    g'(q)=E[Db_q v_0|q]-Cov(b_q,S_l|q).
In the sign convention of actual feedback define S_obs=-S_l, i.e. the log likelihood derivative when low history is changed at fixed high innovations (opposite sign to the pushforward score), obtaining
    g'(q)=E[Db_q v_0|q]+Cov(b_q,S_obs|q).
Exactly here is the endogenous conditioning debt. The true stationary g'(q) is NOT assumed equal to the direct tangent Db_q v_0.

## 2. Separate the posterior reweighting and genuine low-history mixture

Let Gcal denote the actual full complement history on the interval together with the initial full state (one can also retain older complement history). It includes terminal q. Write m_b=E[b_q|Gcal], m_S=E[S_obs|Gcal]. The law of total conditional covariance gives an exact decomposition
    Cov(b_q,S_obs|q)
      = E[Cov(b_q,S_obs|Gcal)|q] + Cov(m_b,m_S|q).
The two terms have different meanings. The first is the change in the actual high posterior at fixed shifted low history, due to its observed low innovations. The second is the change in the mixture of actual complement histories at fixed terminal q. Neither is captured by a deterministic clamped high response, and neither is generally zero.

Indeed at a finite Euler grid with initial state fixed, use high innovation coordinates U rather than high state variables. The high path is the deterministic forward recursion given (L,U). Triangular change of high coordinates has constant Gaussian Jacobian. The posterior high innovation law given L is proportional to gamma(dU) exp(-S_L), with
    S_L = (2 q0 h)^-1 sum ||Delta L_j-h b_L(psi_j(U,L))||².
Only the LOW likelihood has nonlinear curvature in these coordinates; high innovation prior is exactly Gaussian. Its derivative at fixed U under prescribed l is
    -D_l S_L = -(1/q0) sum Z_L,j dot (Delta l_j/h-P_L Db(psi_j)v_j),
where Z_L,j=Delta L_j-h b_L. The minus sign agrees with S_obs above. This gives a direct finite-mesh differentiation proof of the posterior covariance term; high-to-noise map is not treated as independent after conditioning.

### Quantitative debt in an actual regular critical candidate

Use the regular slow candidate hypotheses of 272f and the unweighted slice f=1, hence actual marginal u=I_m/V->0. Since g=(1/V) partial_q log p, E g'=-u. Let beta=.75 and tau>=-.234 and choose a long finite ramp-and-hold window. The joint signed bound of 54ce156 yields >.002 restoring margin for the long prescribed-complement direct high response. The steady same-complement tangent is the pullback forced solution. Uniform pathwise high metric contraction, actual uniform ||P_H psi²||_Lp and ||P_H Kpsi||_Lp, and stationarity show that the transient error in its endpoint mean restoring margin is C exp(-kappa T_hold), with finite uniform C. The time-average proof of 54ce156 has the same steady causal limit by this memory bound. A fixed long enough holding time therefore leaves >.001 actual unconditional direct restoring margin, eventually along the regular critical family.

If such a critical family exists, the preceding exact marginal identity forces
    liminf E Cov(b_q,S_obs|q) >= .001 .
It is not optional to drop the covariance correction. By total covariance, one or both posterior/low-history mixture components must pay it. For D_post=V E Var(b_q|Gcal), D_mix=V E Var(m_b|q), I_post=E Var(S_obs|Gcal)/V, I_mix=E Var(m_S|q)/V,
    |E Cov(b_q,S_obs|q)|<=sqrt(D_post I_post)+sqrt(D_mix I_mix).
The exact total score cost is E S_obs²/V=(1/2) integral E||u_l||²dt. We do not assert it is uniformly bounded in R, nor that either covariance is small. This explicit signed necessary condition replaces an otherwise ambiguous transfer from a deterministic high response to the actual conditional low feedback. It does not prove criticality nor exclude it.

## 3. Full joint high posterior innovation Fisher bound, with actual adapted adjoint

A separate controlled result uses the same high metric. Condition first on the initial state/past, and view high Brownian innovations on [-T,0] as Gaussian reference gamma and low history L as observation. The low likelihood is the Girsanov factor of low drift relative to driftless low Brownian motion, with high trajectory solved causally under fixed L. Reference is well-defined since the prescribed-complement high equation is global in the metric. Localized path-density proof and finite-R moment bounds as above give the posterior log density; alternatively the finite-mesh formula of Sec.2 yields it by the stopped likelihood limit.

For a deterministic Cameron-Martin high innovation direction h in time L², the high state derivative at fixed L is
    w_h(s)=sqrt(q0) integral_{-T}^s U(s,t) h(t) dt,
where U is the actual high tangent propagator. Put D_L(s)=P_L Db(psi_s) P_H. The high innovation directional derivative of the posterior log-likelihood at fixed L is
    D_h log(d pi_L/d gamma)=q0^(-1/2) integral D_L(s)w_h(s) dot dW_L(s)
       =integral h(t) dot J(t) dt,
    J(t)=integral_t^0 U(s,t)^* D_L(s)^* dW_L(s).
This is the crucial adapted adjoint: at EACH fixed t, U(s,t) is a *forward* propagator measurable at s, so the integrand is adapted to the actual full filtration in s. We do not use a martingale inequality after conditioning on L. Stochastic Fubini follows at fixed R from square integrability, and the calculation below gives an actual uniform trace estimate. The weak Cameron-Martin derivative can be obtained first with bounded cutoff and finite-dimensional deterministic directions, then by localization. The low-likelihood normalization given L has zero high derivative.

Let r=rank(L), n=rank(H). For a normalized real low Fourier coordinate e_j, ||e_j||_infty,||D e_j||_infty<=sqrt(2) (constant coordinate even simpler). The kinetic and mass terms are diagonal and have no cross projection. Hence
    D_L^* e_j=P_H[-psi² e_j/6-2a div(e_j Dpsi)],
    ||D_L||_HS² <= C r (Q+G+G2),
where Q=integral psi⁴, G=integral |Dpsi|², G2=integral (Delta psi)². Actual unconditional expectation of these is uniformly bounded. With U(s,t) norm <=(1-.24)^(-1/2) exp(-kappa(s-t)), adapted Ito isometry gives
    E||J(t)||² <= C r integral_0^infty exp(-2kappa s)ds <= C_beta r .
Thus the actual expected Gaussian-relative high innovation Fisher trace on a fixed interval is
    E I_gamma(pi_L) = E integral ||J(t)||²dt <= C_beta r T.
One can use finite-direction projection and Fatou for the inequality; standard closability of the Gaussian weak gradient yields the same Sobolev Fisher bound for posterior densities. This handles a whole jointly stable high union without assuming conditional high Brownian independence. It is a trace cost linear in the number of observed low channels, not O(1).

For clarity, the corresponding expected relative entropy also satisfies
    E D(pi_L||gamma)= (2q0)^(-1) integral E||b_L-E[b_L|actual low history, initial state]||² dt.
This follows by entropy chain rule comparing the actual joint high innovations/low path to independent Gaussian high and driftless low Brownian, and the marginal low innovation Girsanov formula. Initial/past conditioning is retained in both measures. The entropy identity is distinct from the Fisher trace upper; the latter gives an upper C_beta rT via Gaussian log-Sobolev (or its finite-dimensional exhaustion), not an O(1) bound at fixed-fraction low rank.

A concrete consequence: for any 1-Lipschitz endpoint scalar F allowed to depend on the complete L history, the reference fixed-L endpoint map has Cameron-Martin Lipschitz norm <= C_beta sqrt(q0) by high contraction. Gaussian concentration gives a bounded exponential moment for its squared centered value divided by C_beta q0. The entropy variational inequality then implies
    E Var(F | actual L history, initial state) <= C_beta q0(1+rT).
To remove the explicit initial state from conditioning, take the reference scalar center from fixed zero initial high state, which is L-measurable. Uniform high forgetting bounds the difference of Gaussian reference centers by C_beta exp(-kappa T)||x_{-T}||; conditional variance is at most the square error around this chosen center. Thus
    E Var(F | actual entire L past) <= C_beta q0(1+rT)+C_beta exp(-2kappa T) E||x_-T||².
At r fixed this gives O(q0 log R) with T chosen logarithmic. At beta=.19 complement rank is a fixed small fraction but still Theta(V), so this bound is NOT O(q0) for the full high union and it cannot replace B02's shell-specific stronger result. The remaining challenge is a directional posterior estimate or sufficiently sharp bound on the history covariance in Sec.2, not merely another trace estimate.

## 4. Stronger true mesoscopic posterior concentration: path functionals, not only endpoint

For the shell width R^alpha, alpha<=1/16, beta>=.19 proof of 54ce156, retain the full deterministic action-energy lower, rather than throwing away its time information. On the two good auxiliary Euler posterior paths, the original B02 action identity and all mesoscopic noise exponents give
    D_action >= c E0 - negl,
    sup_j w_j||d_j||² + sum h w_j ||d_j||² <= C E0+negl
(where initial weighted fee is negligible with the permitted proof past length, and w_j=e^(lambda t_j)<=1). This follows directly before the endpoint-only inequality (18) in ROUND2: D^+>=E0-o(E), E=E0+w0||d0||², plus negligible initial variation. No new martingale estimate is needed.

Define weighted path norm
    ||d||_X=(sup_j w_j||d_j||²+sum h w_j||d_j||²)^(1/2).
For any scalar F of the high path and actual complement path, 1-Lipschitz in this X norm and centered by its value at zero high path, the endpoint tilt/coupling proof extends: the Euclidean derivative in the action coupling pairs with W_d=(w_j d_j). Because w_j<=1, ||W_d||_X<=||d||_X. Thus when tilt f=1+(A_+/sqrt(q0))^s, the product of tilted gradient with W_d is bounded by s ||d||_X/sqrt(q0), exactly the same as the earlier endpoint cost. The action drift supplies c||d||_X²; synchronized coupling, two marginal bad-set controls and Young yield all fixed p moments O(sqrt(q0)) for F-pi F. The same finite mesh smoothing in the equivalent finite-dimensional norm and stopped likelihood transfer apply. For any fixed recent physical interval the weight is bounded below by a positive constant; approximate continuous path functionals using node interpolation, whose error tends to zero using the actual continuous paths and the mesh increment controls. This proves true actual complement-history conditional concentration for uniformly Lipschitz path functionals on that interval (sup plus L2 norm), not only endpoint evaluations. In particular history-measurable normalized linear time-L2 test directions have conditional covariance operator O_p(q0) on the recent high path; measurable directions and conditional Jensen as in ROUND2. Constants may depend on the fixed recent interval length; no claim of arbitrary growing unweighted interval.

This extends actual conditioning without requiring global posterior curvature. A low score stochastic integral is not automatically Lipschitz in this path norm; the new bound must be used with an additional control on the observation functional, not substituted as if the likelihood were independent.

## 5. Status

The remaining low-history correction is now an exact signed necessary covariance rather than a conjectural mechanism. A regular critical candidate in the deepest mass window must supply at least the proved positive direct return margin via actual posterior reweighting and/or low-history mixture. Innovation-coordinate trace costs and true mesoscopic path covariance bounds are available, but do not upper bound that correction by less than the margin for the full low complement. No proof of the original true critical point or no-go yet; no physical clock/exponent/Jp gate pass. Gate D OPEN. Original frozen single-box conditional IA<IB evidence remains separate.
