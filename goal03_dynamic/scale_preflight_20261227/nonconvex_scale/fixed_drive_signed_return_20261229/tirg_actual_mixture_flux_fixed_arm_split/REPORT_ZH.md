# Actual mixture signed flux: fixed-physical-arm tangents plus a precise label–future conditional residual

This complements tirg_actual_movie_mixture_innovation_flux/REPORT_ZH.md. Original fixed-sign/forward-or-reverse physical labels l=(s,ε), actual invariant initial densities and original latent A/B camera frames. It avoids the coupled posterior tangent in one term, at the cost of retaining an exact real conditional prediction residual. No fictive switched path, no acquisitions.

Use full presented-state history ℒ_t, posterior π_l(t), true mixture drift bbar, direction posterior d_t and gain k_ε=Cov_π(ε,b_l)/√2. In the genuine enlarged filtration including original fixed label l, the same physical state is driven by its own Brownian B^l,
  dX=b_l(X)dt+√2 dB^l,
and actual mixture innovation satisfies
  dI=dB^l+(b_l−bbar)dt/√2.
Consequently d_T=∫ k_ε dB^l+(1/√2)∫ k_ε·(b_l−bbar)dt, since d_0=0. k_ε is still adapted in the enlarged filtration, as it is a genuine past posterior function.

For bounded smooth test F of the original latent finite movie and fixed camera maps D_j, Malliavin duality under the actual conditional fixed-label Brownian, with J^l_{t_j,t} the physical fixed-arm flow tangent, gives the exact decomposition (localized then extended with actual score/tangent integrability):
  **E[ε F]=E Σ_j ∇_j F · ∫₀^{t_j} D_j J^l_{t_j,t} √2 k_ε(t) dt
      +(1/√2)∫₀ᵀ E[F k_ε(t)·(b_l−bbar)]dt.**
The first term is a vector flux under the same true original mixture film law m (condition vector on that film), using only fixed-arm tangent. It does not require the augmented posterior derivative. Actual forward high contraction may apply; reverse-arm tangent still needs its true adjoint score bound or a correct time-reversal transformation. The second term must be kept. For constant F it is zero by instantaneous posterior centering.

At each t define genuine future message F_l(t)=E[F|l,ℒ_t], which includes the actually fixed past frames and original future Markov propagation of that same l. Exact
  **E[F k_ε·(b_l−bbar)]
       =E[k_ε·Cov_{π_t}(F_l(t),b_l(X_t))].**
Thus the cost of using fixed-arm tangent instead of coupled posterior tangent is exactly a real label–future conditional prediction covariance. It vanishes if the original remaining test prediction is identical in all arms given actual past, not in general. The scalar residual may itself be converted to a flux with true source-specific conditional estimates; do not assume intermediate switched-path density dominated by the actual mixture merely from this formula. One can alternatively use the original coupled posterior innovation flux to represent both at once.

This decomposition exposes two concrete physical targets: fixed-arm tangent projection of k_ε and true remaining prediction covariance. Neither hidden posterior norm nor unconditional current energy is the measured p_B,J_B by itself. If their combined true gradient dual norm is p_BJ_B R^{o(1)}, the earlier latent negative-Sobolev/Wasserstein argument pays original detector KL without a normalized tail assumption. No claim such a bound has been proved. Gate D open, no new physical acquisition, confirmation, Phase04.
