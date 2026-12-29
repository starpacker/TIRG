# Actual marked return: combine the third centered update with mark drift, pay its direct Gaussian derivative fees

Original actual M1, true fixed-sign low-history filter, fixed original detector and same fast kernel κθ of the low-power gain. This strengthens tirg_actual_weighted_joint_gain_return/REPORT_ZH.md for w a genuine smooth low state mark (for example an original single-frame bounded observed mark averaged over its Gaussian detector noise).

Set δh=h−πh, δF=F_s−πF_s, F_s=P_s g0, f the previous augmented high-pair observable with ∇_L f low-known. Conditional covariance c=π(δh δF), a=Δ_Lw+π b_L·∇_Lw, v=√2∇_Lw. Exact weighted kernel has mark evolution term E[a c]+E[v·H_s]/√2 with H_s=Covπ(δh δF,b_L)+2π[δh∇_L F_s]. Because ∇w is known under the actual low history,
  **E[a c]+E[v·H_s]/√2 = E[δh δF Lw]+2 E[δh ∇_Lw·∇_L F_s].**
This combines the actual conditional predicted drift and the genuine third centered covariance into the *actual* physical product b_L·∇w. No separate bound on a covariance of unobserved low drift is taken, and neither term is omitted. Equivalently, use the conditional covariance of f,wF_s and the true generator product rule; the extra gain/Dirichlet term is −πF_s Covπ(h,b_L)·∇w and cancels the corresponding πF_s term from Covπ(f,F_s Lw). Thus this is a consistent exact regrouping, not a stochastic conditioning shortcut.

Let w=E[a0(Y)|X_L], Y=D X_L+Σ^1/2 ε original linear Gaussian frame, |a0|≤1, E a0²≤p² on the actual mixture/arm to which the bound applies. T=Σ^−1/2 D. From exact detector derivative identities:
  ||∇w||_∞≤||T||_HS, E||∇w||²≤||T||_HS² p²;
  ||Δw||_∞≤√2||TT^T||_HS, E|Δw|²≤2||TT^T||_HS² p².
These hold conditioning only on original instantaneous physical low state and its independent detector noise; no extra camera noise model is added.

For every bounded low-history-known v0, E[v0² δh²]≤E[v0² h²]≤2E[v0² Z²]. The actual stationary radial tail beyond 50R yields
  **E[v0² δh²]≤C R²(Ev0²+||v0||_∞² e^(−cR³)).**
This remains true for correlated marks. No directional Varπ h=O(R^-1) is needed. Write J=√Varρ(g0) (or an actual physical directional J bound on this norm), κθ∼R², kernel Kτ(s)=e^−κθ(s−τ) 1_{s≥τ}.

## Paid direct weight-evolution terms

Diffusion part of Lw:
  |∫Kτ(s) E[δh δF Δw] ds|
  ≤ C R ||TT^T||_HS (p+e^(−c'R³)) J /κθ
  ≤ **C R^-1 ||TT^T||_HS (p+e^(−c'R³)) J.**
We used ||δF||₂≤√Varρ F_s≤J.

Direct gradient cross:
  |2∫Kτ(s) E[δh∇w·∇_L F_s] ds|
  ≤ C R ||T||_HS (p+e^(−c'R³)) (2κθ)^−1/2 [∫τ∞ EΓ(F_s)ds]^1/2
  ≤ **C ||T||_HS (p+e^(−c'R³)) J.**
The actual invariant semigroup energy paid ∫₀∞ EΓ(F_s)=J²/2. These retain both small measured factors, with explicit normalization factors of the original detector. If ||T||_HS≤R^{o(1)} and p has finite-power lower, both are compatible with pJ R^{o(1)}. Otherwise keep the factors exactly. For the previous direct weight wΓ(f,F_s), the stronger R^-1/2 pJ remains.

## Remaining physical mark drift

The one remaining mark-evolution product is exactly
  **∫τ∞ Kτ(s) E[δh δF (b_L·∇w)] ds.**
Its sign and normalization cannot be inferred from Gaussian derivatives, the global radial tail or global drift energy. The derivative ∇w lies only in the original detector directions, so this is an identifiable physical projected drift fee. To use the bound for original B movie weights need explicit full rolling mark evolution and latent/noisy between-history terms; one-frame proof does not replace those. Also retain weighted R', shifted G_f·G_s signed pairing, and actual p_B,J_B normalization. Gate D not passed. No new physical data, no confirmation, no Phase04.
