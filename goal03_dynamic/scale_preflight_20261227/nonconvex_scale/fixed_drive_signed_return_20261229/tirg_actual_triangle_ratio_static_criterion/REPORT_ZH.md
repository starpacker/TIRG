# Actual two-hidden-leg Q1/Q0: a static separation criterion avoiding hidden joint small-ball inversion

Original M1 R≥4, actual collaborator square T0=WG+D J_y=2S_b|y_b|²+2S_c|y_c|², W=S_b+S_c, H=S_d+S_e, G=|y|², Qt0=E T0, Q1=E HWG, same original stationary fixed physical sign. d=b+c, e=c−b. Distinguish physical powers P_j=E S_j, P_W=P_b+P_c, P_H=P_d+P_e. No Gaussian phase or hidden independence. This derives a second interpretable sufficient criterion for the collaborator positive grouped contribution; not the full Gate D.

The real 2×2 block T=T_d+T_e has smallest singular value at least ||X_d|−|X_e||. This immediate reverse triangle bound holds for complex linear plus anti-linear maps; hence exact
  T0≥c S_b S_c (√S_d−√S_e)²,
  Q1≤C E[H² W²].
The collaborator already used small absolute radii; here use *difference of physical mean powers* and only original visible marginal scores, rather than a hidden joint small-ball estimate.

Assume the following separate critical static conditions have been proved along the actual original family (none assumed true in this note):
1. P_W²/(P_bP_c)≤R^{o(1)}, P_H≤R^(1−β) for some β>0.
2. E H⁴≤P_H⁴ R^{o(1)}, E W⁴≤P_W⁴ R^{o(1)} (fixed fourth powers only, not all-order normalized exponential moment).
3. For a real quadrature of each b,c, its true *marginal* stationary Fisher I_i obeys P_i I_i≤R^{o(1)}, using same quadrature convention and fixed factors.
4. Actual static mean-power separation
   |√P_d−√P_e|≥√P_H R^{-o(1)}
   (a comparable distinct fixed wave-number dispersion would suffice; not inferred from bare K).

Let V=(√S_d−√S_e)². Reverse triangle in true joint L² gives E V≥(√P_d−√P_e)²≥P_H R^{-o(1)}. Also E V²≤C E H²≤P_H² R^{o(1)} from condition2. These need no conditional independence.

For either b or c, actual one-dimensional quadrature density q has sup q≤∫|q'|≤√I_i (finite Fisher and integrable density). Thus for every fixed η>0,
  P(S_i<P_i R^-η)≤C (P_i I_i)^1/2 R^-η/2=R^-η/2+o(1).
The bad event E_b∪E_c then contributes E[V 1_bad]≤(E V²)^1/2 P(bad)^1/2≤P_H R^-η/4+o(1), negligible relative E V. Hence
  **Q0≥c P_bP_c R^-2η E[V 1_good]≥P_bP_c P_H R^-2η-o(1).**
Because η may be arbitrarily small fixed, this is the required subpower lower Q0≥P_bP_c P_H R^{-o(1)}. Upper Q1≤C (E H⁴ E W⁴)^1/2≤P_H² P_W² R^{o(1)}. Since g_R²=.0012/R, conclude
  **g_R² Q1/Q0≤(P_H/R)(P_W²/(P_bP_c)) R^{o(1)}≤R^-β+o(1).**
This exactly satisfies collaborator's positive grouped contribution criterion (at any slightly smaller exponent), without a full hidden determinant density small-ball estimate, negative moments, or all higher normalized moments. If P_d,P_e happen to be equal to leading order, this sufficient condition may fail even though phase decorrelation yields actual T0 large; then use the agent's more general tilted hidden Fisher bound instead. If P_H not sublinear, no claim.

Crucial caveat: current actual coarse global radial/energy tails give powers ≤CR and full fixed-coordinate score possibly CR, not the relative critical-normalized marginal conditions 1–4. The true marginal score may be far smaller than full-field score owing to high conditional gradients; cannot substitute one for other. These four static measurements/bounds, independent of any arrow sign, give a clean physical target. The collaborator internal positive contribution still has cancelling return and endpoint residuals; even proving this ratio does not establish entire F, C+D, or KL. No physical acquisition, confirmation or Phase04. Gate D remains open.
