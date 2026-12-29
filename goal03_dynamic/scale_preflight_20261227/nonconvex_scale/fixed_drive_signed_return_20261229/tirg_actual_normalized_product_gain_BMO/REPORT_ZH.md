# Actual fast force-action tail and normalized product-return BMO price

This uses the actual quartic potential exponential tail and the collaborator's H¹–BMO stopping criterion. Original M1, fixed physical drive, actual low filter, same-film bounded product UW or projected-mark product with E|product|≤ε≤pJ. This pays the full paired gain and residual only at the coarse **high-pair/R** normalization, not the stronger unnormalized directional suppression previously sought.

## 1. Actual force action exponential envelope

From tirg_actual_quartic_energy_exponential_tail, LU≤C R⁵−c||∇U||², U≥−C R³ and g²||β||²≤δ||∇U||²+C_δ R⁵. Over the true interval [−T,0] set A_t=∫_{−T}^t ||∇U||², M_t=√2∫∇U·dB so bracket 2A. Actual Itô inequality
  U_t−U_−T≤C R⁵ T−c A_t+M_t.
The exponential supermartingale with coefficient c/2 gives
  P(sup_t(M_t−(c/2)A_t)>s)≤exp(−c s/2).
Together with the original stationary potential tail, for T=N logR/κθ this proves
  **P(∫||b||²dt>C R³(1+logR)+s)≤C exp(−c' s)** for s≥0 (fixed constants adjusted).
In particular true fast path ∫||b||²≤CR³(1+logR) except ≤Ce^−cR³, and all fixed action moments have this polynomial scale. No reference Gibbs or new time integration. True path radial sup bound gives Γ(f)≤CR for augmented f=h−l+2θXi/(σg), Δf=0, |f|≤C(Z+R), |h|≤C Z, on the safe event.

## 2. Complete residual cost at coarse normalization

Since Lf=−κθ h+R'+low-known, conditional covariance of R' agrees with R0=Lf+κθ h. On the true safe path,
  ∫e^(κθt)|R0|dt
  ≤ (∫e^(2κθt)Γ(f)dt)^1/2(∫||b||²dt)^1/2+κθ∫e^(κθt)|h|dt
  ≤ C R sqrt(1+logR).
Rare-path moments are polynomial by the above action and radial sup tails, so Cauchy with exp rare probability suffices. In the same-film product return Q_t=E[UW|full past], Doob weak-L1 pays E sup|Q| and E sup|πQ|≤C ε(1+log(1/ε)). Conditional product can be paired without factorizing: E[π|Q| π|R0|]=E[π|Q| |R0|]. Therefore
  **|∫e^(κθt) E Covπ(Q_t,R')dt|
      ≤ C R sqrt(1+logR) ε(1+log(1/ε))+poly(R)e^−cR³.**
This is an absolute coarse residual cost; it does not use the sought signed cancellation.

## 3. Actual stopped BMO bound for G_f/R

The true filter equation is dπ f=π Lf dt+G_f·dI/√2. On the same analytic [−T,0], stop at the first actual low-history time with πZ>CR or πV>CR³ (including at start). By true physical path tails and Doob weak-L1 on E[(sup V−threshold)_+|low past] and the corresponding radial term, this event has exponentially small probability; thresholds are fixed safely above the physical Lyapunov envelopes. Conditional projections continuous; no untracked large overshoot.

For any low-history stopping time s before this stop, the actual potential inequality gives
  E_s∫_s^(0∧stop) π||b||²dt=E_s∫_s^(0∧stop)||b||²dt≤C R³(1+logR).
The actual stopped discounted mean-gain martingale K has increments
  K_t−K_s=∫_s^(t∧stop) e^(κθu)G_f·dI/√2
    =e^(κθ(t∧stop))π f_{t∧stop}−e^(κθs)π f_s
      −∫_s^(t∧stop)e^(κθu)(π Lf+κθπ f)du.
Here |πf|≤CR and πΓ(f)≤CR up to stop; π|Lf|≤sqrt(πΓ(f) π||b||²). Cauchy gives conditional square bound of its drift integral ≤(CR/(2κθ)) C R³(1+logR). The κθπf integral and boundary are O(R). Thus
  **||K||_BMO≤C R sqrt(1+logR)**, or normalized K/R subpower.
This is actual stopping-time conditional control, rather than only unconditional Riccati. It does not claim unnormalized gain BMO=O(1).

Apply H¹–BMO duality to Q's true low martingale with H¹≤C ε(1+log(1/ε)) from tirg_actual_full_product_H1_gain. The stopped portion of the shifted gain product is ≤C R sqrt(1+logR) ε(1+log(1/ε)). The discarded after-stop piece is exponentially small times a polynomial: the full discounted mean-gain martingale has polynomial L⁴ maximal moment by the above integration-by-parts expression, Doob L⁴ for the conditional path sup f, and Minkowski in time for π|Lf| (stationary fixed polynomial moment; Fourier dimension O(R³), radial and Q4 moments). BDG L⁴ bounds the second moment of its bracket. Cauchy on the rare stop event and bounded Q's L² bracket therefore controls the discarded part.
  **|∫e^(κθt)E G_f·G_Q dt|≤C R sqrt(1+logR) ε(1+log(1/ε))+poly(R)e^−cR³.**

## 4. Precise physical normalization caveat

All terms of the exact same-film product high-pair return are now compatible with pJ subpower **after dividing h by R**, the ordinary full-field engineering-to-physical quadratic normalization. This matches the much coarser static radial size estimate; it does not show any extra directional power for the full unnormalized h or solve the critical low-mode normalization. Actual original lower-scale sources may have coefficients involving smaller low P_i, or need genuine R^-1 conditional pair variance, so one may not declare this enough for entire C_o+D_o. In particular pure hidden posterior innovations r_s,r_t and original noisy between-history residual remain. The benefit is a strict physically sourced fast-action and gain envelope with measured mark factor, available for actual source coefficients where the explicit 1/R is justified. Gate D not passed. No new acquisitions, confirmation, or Phase04.
