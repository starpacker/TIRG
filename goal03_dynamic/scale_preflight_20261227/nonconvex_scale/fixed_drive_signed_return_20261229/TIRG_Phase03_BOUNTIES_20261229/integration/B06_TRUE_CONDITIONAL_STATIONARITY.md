# Actual conditional nonzero-mode stationarity: rigorous test before adiabatic zero-mode feedback

B06 supplementary to B06_CUBIC_FEEDBACK_REQUIREMENT.md. The original M1 zero-mode drift has a positive active source but unknown hidden nonlinear feedback. A tempting calculation clamps the zero mode q and treats all other modes as a separate stationary subsystem, then differentiates that force in q. This is **not** the actual conditional distribution unless an explicit conditional current error is paid; the following exact identity gives that error in true physical units. No new physical experiments.

Use the B06 scaled original variables psi=q+eta, V=R³, noise sqrt(2/V), K=-9D² and a=9 sqrt(3) .02 in the positive drive arm. On the mean-zero subspace the frozen-q generator acting on G(eta) has true drift coefficient

b_H(q,eta)= -K eta -tau eta -P_H(eta³)/18 - q P_H(eta²)/6 - q² eta/6 + a P_H|D eta|².

This is merely the instantaneous full drift evaluated at q; actual full stationary conditional hidden density mu_q need not be invariant under this generator. The active term is independent of a uniform shift q, while the q-dependence of the thermal drift enters both an effective mass shift q²/6 and a quadratic interaction q P_H eta²/6. The second part cannot be removed by a mass-only critical tuning argument.

Let L_H^q denote the frozen coefficient generator on eta, rho(q,eta)=rho_0(q)mu_q(eta) the actual joint stationary density, b_0 original zero-mode drift B-lambda q-q³/18+F, and bar b_0(q)=E[b_0|q]=(1/V)partial_q log rho_0. Direct division of the stationary Fokker–Planck equation gives exactly in weak form

(L_H^q)^dagger mu_q =
 rho_0^-1 partial_q {rho_0 [mu_q(b_0-bar b_0) - V^-1 partial_q mu_q]}.       (1)

This is a real conditional transport/source equation. The right side is the residual zero-mode flux inside conditional hidden configurations. Its integral over eta is zero because the total marginal q current vanishes. It is not zero configuration-by-configuration.

For any (square-integrable smooth) hidden-only test G(eta) and smooth compact scalar chi(q), one obtains by stationarity of chi(q)G(eta),

E[chi(q) L_H^q G(eta)] =
 - E[chi'(q) Cov(G,b_0|q)] + V^-1 E[chi'(q) partial_q E(G|q)].              (2)

Proof: split E[G b_0|q] into conditional covariance and product of conditional means, then integrate the product with chi''/V by parts using rho_0 bar b_0=rho_0'/V. This proves (2) even where (1) is only weak. Since known B-lambda q-q³/18 is constant given q, Cov(G,b_0|q)=Cov(G,F|q). All those bare terms cancel. The remaining hidden feedback covariance, not total drift, determines whether a clamped-q hidden simulation would be physically representative.

## Conditional slow-limit test

Let S=Var q, z=(q-m)/sqrt(S), f_z standardized true marginal, score s_z=(log f_z)'. Use chi(q)=h(z). Integrating the derivative term in (2) by parts once more yields

E[h(z)L_H^q G]
 = -(1/sqrt(S)) E[h'(z) Cov(G,F|q)]
   -(1/(V S)) E[bar G(q)(h''(z)+h'(z)s_z(z))].             (3)

For bounded h' and h'', the right side vanishes along a putative critical family if all the following actual inputs hold:

- ||Cov(G,F|q)||_1=o(sqrt(S)),
- V S→infinity, and ||bar G||_2(1+||s_z||_2)/(V S)→0.

The first follows, for a given G, if E Var(G|q) is uniformly bounded and E Var(F|q)=o(S); that self-averaging assumption is not supplied by total radial energy or spectral support. One may prove it only for a genuinely fast subspace/test using the actual conditional high-shell estimates, not for every nonzero mode by saying the zero mode is slow. The standardized Fisher condition is independently required (a full absolute score bound does not directly establish it). Under these conditions the actual conditional hidden law is weakly approximately stationary under frozen q over standardized-zero-mode strata, tested by the specified G and h. To differentiate its limiting conditional force or assert convergence to a unique frozen stationary response also needs uniform mixing/response regularity and control of q-dependent parameters; (3) alone does not supply them.

The cubic necessary condition from the companion handoff remains: in a conventional putative critical family with V S²→infinity and nondegenerate standardized Gram, actual conditional hidden force's cubic projection must approach 1/18. Equations (1)-(3) identify exactly when a clamped hidden subsystem calculation could contribute to that projection. This blocks an unjustified shortcut: treating frozen-q active high means as actual, or assuming the q³ coefficient is unrenormalized. The original physical question whether xi diverges remains unresolved; xi and S need separate proof. No new data, fixed zero-field and frozen detector, Gate D OPEN.
