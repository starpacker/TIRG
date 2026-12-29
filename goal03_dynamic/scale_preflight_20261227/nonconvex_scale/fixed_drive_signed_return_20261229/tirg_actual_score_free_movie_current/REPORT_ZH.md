# Actual fixed-drive movie posterior current without evaluating the stationary score

Companion exact KL increment and observed Hodge martingales. This is an alternative exact reached conditional current identity on the original full noisy movie, exploiting actual stationary integration by parts and both forward and backward tangent flows. It may be used in the fixed-drive tail condition or more sharply in signed 15-block source tests. No new physical data, no learned score, no replacing backward flow by forward.

Let X stationary true original fixed sign arm with drift b, positive stationary density ρ, v=b−∇logρ. Actual movie Y_j=D X_{t_j}+N_j, whitened independent unit Gaussian N_j, same original five times. Fix u in film interval, e_i coordinate (or a camera row vector), and a smooth bounded test F(Y). Conditional on *true state* X_u=x, stationary Markov past and future are independent; past propagated by the actual stationary reverse generator b†=2∇logρ−b, future by original physical drift b. Let
    G_u(x)=E[F(Y)|X_u=x].
Actual stationary IBP gives exact
    E[v_i(X_u)F(Y)] = E[b_i(X_u)F(Y)]+ E[∂_i G_u(X_u)].
The sign is plus: integrate −∫(∂_iρ)G=+∫ρ ∂_iG.

Represent conditional past/future with their respective actual tangent matrices J^{(u)}_j (derivative of X_{t_j} with respect to state X_u in oriented conditional path, J=I for t_j=u). With finite-R regularity and localization,
    ∂_i G_u=E[Σ_j ∇_j F(Y)·D J^{(u)}_j e_i |X_u].
Conditional latent trajectory and tangent are independent of the original instrument noises. Independent Gaussian readout integration by parts therefore gives the exact posterior formula
    **E[v_i(X_u)|Y]
       = E[b_i(X_u)+Σ_j N_j·D J^{(u)}_j e_i |Y].**
This contains the known forward physical drift and two genuinely oriented tangents, no direct gradient logρ evaluation. It is an identity for all smooth tests and extends by density once required moments verified. At endpoints or for future-only windows no reverse tangent is needed for the corresponding j; for an interior time it generally cannot be dropped.

For a camera row multiply e_i by D^T row at the source and project as above. Integrating over u, conditional expectation Fubini and Hölder yield an upper for the signed integrated current in the true film:
    || E[∫_s^t D v du |Y] ||_p
      ≤ || E[∫_s^t D b du |Y] ||_p
         + C_p || {∫_s^t D J^{(u)}_j D^T du}_j ||_{L^p(path;HS)}.
Gaussian N independent of latent tangent coefficient, so C_p depends only on fixed film dimension. A more aggressive approach retain correlation between known drift and tangent innovations rather than separate triangle. This is complementary to exact Hodge-row martingale (which instead pays reference primitive and residual); it can be useful if actual low drift already controlled by critical slow response and high-force conditional filter.

For equal playback mixture with label ε, represent reversed paths by actual forward sample with reversed observed order. Since physical v(X) is a state function, conditional mixture signed source is the difference of the two fixed-forward-order conditional quantities, with actual posterior direction reweighting; p-norm bounded by corresponding fixed-arm moments. No independence of ε and latent history or replay label is assumed. Use directly in the posterior integrated-current option of tirg_actual_KL_tail_current_increment_route.

Important limitation: formula eliminates explicit stationary score from the integrand, NOT from true reverse tangent b† nor from conditional stationary law. Actual nonconvex critical low drift and measured whitening may still grow; reverse tangent cannot be bounded by forward contraction alone. Need true finite-R global integrability (available under localized polynomial-tail regularity with tangent moment control); if not uniformly available retain as a conditional identity with truncated test and localizations. No scale-subpower claim, no tail PASS, no critical Gate D PASS.
