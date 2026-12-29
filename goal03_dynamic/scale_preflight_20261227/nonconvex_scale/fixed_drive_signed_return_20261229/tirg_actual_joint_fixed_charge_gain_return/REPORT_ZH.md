# Actual fixed-charge gain: direct finite-lag conditional return kernel without demanding ordinary pair variance first

Original M1, fixed physical sign σ, actual true stationary full low-history filter π, original full generator L and semigroup P_s. This builds on the low-power gain exact cancellation. No auxiliary Gaussian dynamics or additional observation. The ordinary high-pair variance bound is a sufficient route, but the Gate D target is a *signed covariance with reached movie tests*, so the following direct alternative avoids requiring an unsigned pointwise high-pair bound as a premise.

Let h=∫eH², l=∫eL², Xi the real low coordinate for fixed nonzero e, θ a fixed deterministic split (e.g. 1/16). Define
  f=h−l+(2θ/(σg))Xi,  ζ=∇_L(l−(2θ/(σg))Xi).
Then f−πf=h−πh, ∇_L f=−ζ and the exact augmented low-drift gain G_f=Covπ(h,b_L)−2ζ. The actual low-power gain and kinetic split give
  Lf=−κθ h+R'+low-known,
  κθ=2r+2(1−θ)K*+θ K_i≥14.875 R² at θ=1/16, r≥−R².
R' is exactly the physical residual in tirg_actual_low_power_gain_quartic/REPORT_ZH.md; in this direct kernel keep the scalar random mass terms in R' rather than treating them as deterministic. All L²H² bulk terms have canceled in the α gain contrast, but θ's other cubic terms and active/boundary residuals remain. EΓ(f)=O(R) directly by E Z=O(R) and g²=.0012/R. There is no claim E||G_f||²=O(R) until paid.

## 1. Exact reached conditional covariance lag equation

For any bounded smooth final state test g0 (e.g. original camera Gaussian-conditioned likelihood feature or a reached time-even/odd test), put F_s=P_s g0, C(s)=E Covπ(h,F_s). All expectation is true original same-sign stationary law and its actual low filter. Define G_s=Covπ(F_s,b_L)+2π∇_L F_s. The exact integrated stationary filter polarization for f,F_s is
  0=E Covπ(f,LF_s)+E Covπ(F_s,Lf)+2 E Γ(f,F_s)−½ E G_f·G_s.
Since f−πf=h−πh and ∂_sF_s=LF_s, it follows
  **C'(s)=κθ C(s)−S(s),**
  S(s)=E Covπ(F_s,R')+2 E Γ(f,F_s)−½ E G_f·G_s.
This is the actual *signed* joint source; not the unsigned conditional variance of h. Boundedness of C(s) at infinity and κθ>0 give the exact decaying future kernel
  **C(τ)=∫_τ^∞ exp(−κθ(s−τ)) S(s) ds**, for every actual τ (including .004). This comes from the stationarity lag equation, not unstable backward integration from a prescribed terminal time. R' remains actual and correlated; no unproved random-mass separation. If g0 is low measurable, C(0)=0 gives an exact exponential signed sum rule ∫₀∞e^−κθs S(s)ds=0, but no individual term sign.

## 2. Integrated actual joint gain energy and paid direct return

For V(s)=E Varπ(F_s), the same stationary polarization gives
  V'(s)=−2 E Γ(F_s)+½ E||G_s||².
At finite R the true confining model mixes; V(∞)=0 and ∫₀∞E Γ(F_s)=Varρ(g0)/2 by the original invariant semigroup. Thus
  **∫₀∞ E||G_s||² ds=2[Varρ(g0)−V(0)]≤2 Varρ(g0).**
For low-measurable g0, equality with 2Varρ(g0). The actual predictor gain includes the direct low derivative, and its entire integrated energy is controlled, without bounding the volume-scale Varπ b_L.

Consequently the true finite-lag direct term has a positive-power bound even without any conditional covariance bound for h:
  |2∫_τ∞e^−κθ(s−τ) EΓ(f,F_s)ds|
  ≤2 √(EΓ(f)) (2κθ)^−1/2 [∫_τ∞ EΓ(F_s)ds]^1/2
  ≤ C R^−1/2 √Varρ(g0).
The joint innovation term instead has exact signed price
  |½∫_τ∞e^−κθ(s−τ) E G_f·G_s ds|
  ≤ C R^−1 (E||G_f||²)^1/2 √Varρ(g0).
This is O(R^−1/2) if the shifted true gain is O(R^1/2) in L², but its full norm is currently unproved. More focused: the actual required bound is the signed pairing with G_s over the fast kernel, not the total gain norm; the derivative/gain cancellation already preserved in the exact S must not be destroyed by separate absolute bounds when treating the full movie. The remaining thermal/active physical residual is likewise E Covπ(F_s,R') integrated over the fast kernel, not E Covπ(h,R').

This is an exact route to target the true reached observable directly, so it may bypass the stronger ordinary high-pair directional variance theorem. To apply to Gate D must pay the actual signed integrated R' and gain pairing with each original time-even/odd marked prediction and the between-low-history/noisy-camera cut terms. Must not use the absolute R^-1/2 estimate alone as p_BJ_B dominance; compare with actual physical normalization. Original h=.004, actual critical scale, and full Jp gate unchanged. No new physical acquisition, no confirmation, no Phase04.
