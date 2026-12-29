# Actual hidden ordinary Fourier pair: direct high-noise variance O(R^-1), recurrent low feedback retained

This uses the already proved actual pointwise high tangent shell contraction (Λ=.1 R² on safe thin H under bare physical envelope r_R/R²≥−1) and true stationary radial moments, not active conditional Gibbs log-concavity. It applies to the ordinary hidden pairs that remain after actual kinetic weighted HH source Ward. No new sample, no camera change.

For fixed nonzero visible charge q, take real/imaginary component of h_q=∫ e_{−q}(r) φ_H(r)² dr, H selected physical high shell disjoint visible (analytic split, original full field not truncated anew). Translation gives Eρσ h_q=0 in each actual arm. State derivative ∇_H h_q=2 P_H(e_{−q} φ_H), ∇_L h_q=0, so by Parseval and actual E||φ_H||²≤C R,
  ||∇_H h_q||_{L²(ρσ)}²≤C R
for each fixed charge (normalization of complex component harmless constant). No independence of high modes needed.

## 1. True stationary martingale decomposition of h_q
On original two-sided stationary actual process with additive D=1 noise, fixed actual arm, write P_t true full generator. For smooth polynomial h_q, standard finite-h martingale of P_{-t}h_q(X_t) and stationarity give
 h_q(X_0)=P_T h_q(X_{−T})+√2∫_{−T}^0 ∇P_{−t} h_q(X_t)·dW_t.
At fixed finite R true unique confining diffusion mixing gives P_T centered h_q→0 in L², and actual gradient energy ∫₀∞ E||∇P_t h_q||²dt=Var(h_q)/2 finite. Hence take T→∞ to obtain exact full stochastic integral. No Gaussian dynamics. This is a mathematical latent-history representation; camera does not observe Brownian increments.

Actual high derivative equation on full dynamics
 U_H(t)=∇_H P_t h_q = S_H(t)∇_H h_q + ∫₀ᵗ S_H(s) A U_L(t−s) ds
with real S_H=e^{t[L+(Db)_HH^T]}, pointwise domination ||S_H(t)w||₂≤e^−Λt||w||₂. Thus exact split of random stationary h_q:
  **h_q(X0)=M_H^init + M^feedback,**
  M_H^init=√2∫_{−∞}^0 [S_H(−t)∇_H h_q](X_t)·dW_{H,t}.
M^feedback contains entire low-noise stochastic integral plus driven high-gradient integral (which still contains all prior low/high interactions). Stochastic integrand is deterministic semigroup function of current state/time, so adapted; no future-dependent weights inside Itô integral.

By actual Itô isometry and shell contraction
  **E|M_H^init|²≤2||∇_H h_q||² ∫₀∞ e^−2Λt dt≤C R/Λ=O(R^−1).**
For initial layer older than a=N log R/Λ, variance ≤C R^−1 e^−2Λa. This is genuine positive-power direct high ordinary-pair fluctuation under true actual stationary nonreversible law. Contrast raw weighted kinetic pair h_{K,q} ordinary gradient can be O(R²) larger, hence earlier exact kinetic Ward is needed first. Direct β high-high terms still have residual actual quartic/time score products.

## 2. What is paid in a conditional signed covariance
For any actual predictor F∈L² (bounded full common movie test or state mark), and any genuine conditioning Y (including cut noise and original B movie),
  ||Cov(M_H^init,F|Y)||_{L¹}≤||M_H^init−E[M_H^init|Y]||₂ ||F−E[F|Y]||₂
                                ≤ C R^−1/2 ||F||₂.
The real setting may also include s; same-arm proof then averaged s, no cross-arm density transfer. This is a rigorous **additive** direct high noise covariance bound. Requires use of the actual underlying hidden path to interpret M, not accessible observed state. Signed difference of two arms/playback can be bounded by sums if only this direct piece separated, but that loses possible Jp and does not pay all feedback. If counterpart has actual directional norm ≤p_B or J_B, get that factor times R^-1/2; still must compare to other factor. Cannot infer p_B from small hidden norm.

Important: M_H^init and M^feedback are not necessarily orthogonal (both high integrals may correlate); this does not bound total h_q variance by O(R^-1). Nor does it give Poincare of actual conditional high state given low or full camera. Conditioning only on low past does not make driven high integral vanish. The exact low-mediated term is where critical energy/operator mixing and actual signed conditional response can persist. This relative structural gain targets only the explicitly isolated ordinary high-pair direct noise, not whole hidden force, full movie or Gate D. No new physical data.
