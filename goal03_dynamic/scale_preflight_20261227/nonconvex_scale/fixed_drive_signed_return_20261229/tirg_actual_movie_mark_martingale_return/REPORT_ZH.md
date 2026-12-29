# Actual finite-movie mark: martingale weighting avoids the mark's physical drift fee

Original M1, original noisy multi-frame camera output, true same-sign full low-history filter π. Extends the exact low-power gain and fast reached covariance route to an actual finite movie mark without treating a rolling mark as a stationary state function. No new observation, no detector changes, no assumption that a posterior on the stronger low history equals the measured posterior.

Let time 0 be the cut, and let A=a(Y_{t_1},…,Y_{t_k}) with t_j≤0 be a bounded actual original camera movie mark, |A|≤1, E A²≤p² in the actual arm (or ≤2p² if p² is the equal-arm mixture norm). Here each Y is the original Gaussian noisy readout of the observed low coordinates at its frozen frame. The detector noises may be analytically averaged, not exposed to the physical dynamics. Denote actual full continuous low filtration by ℒ_t and w_t=E[A|ℒ_t], t≤0. This is a true bounded martingale; E w_t²≤p², |w_t|≤1. At finite R in the localized continuous low diffusion filtration, the normalized actual innovation I admits the usual martingale representation, so dw_t=v_t·dI_t (or the corresponding predictable projection; if additional orthogonal martingale exists, it has no covariance with the filter innovation). Exact energy
  **E∫_{-T}^0 ||v_t||²dt ≤ E w_0²−E w_{−T}²≤p².**
All original camera noises are integrated in this mark projection, so their discrete readout times do not create physical observation jumps in ℒ. No assumption w_t is itself an original-camera posterior mark.

For actual h_i and augmented f=h−l+(2θ/(σg))Xi, let F_t=P_{τ−t}g0, J²=Varρ(g0), where τ≥0 is actual next lag (e.g. .004). Let c_t=Cov_{π_t}(f,F_t)=Cov_{π_t}(h,F_t). The actual full filter covariance SDE, with ∂tF_t+LF_t=0, is
  dc_t=(-κθ c_t+S_t)dt+(1/√2)H_t·dI_t,
  S_t=Cov_{π_t}(F_t,R')+2π_t Γ(f,F_t)−½ G_{f,t}·G_{F_t,t},
  H_t=Cov_{π_t}((h−π_t h)(F_t−π_t F_t),b_L)+2π_t[(h−π_t h)∇_L F_t].
Here κθ deterministic ≥14.875R² (θ=1/16 and original r≥−R²), R' contains the exact actual residual after cancellation of L²H² bulk and kinetic gain. No random mass replaced by constants.

## 1. Exact finite-block signed return for the arbitrary actual past movie mark

Product Itô, using that w has *zero finite-variation drift*, yields after integration
  **E[A c_0]=E[w_0 c_0]
     =e^(−κθ T) E[w_{−T} c_{−T}]
      +∫_{−T}^0 e^(κθ t){ E[w_t S_t]+(1/√2)E[v_t·H_t] }dt.**
The first equality holds since c_0 is actual low-history measurable. This is an exact alternative to the stationary smooth-mark equation, not a frozen weight approximation. It avoids the term E[(h−πh)(F−πF)Lw] entirely, including the unpriced physical low drift b_L·∇w, at the cost of a true martingale innovation pairing. If T spans only the fast past window while the movie began earlier, w_{−T} already contains the appropriately conditioned actual mark; no loss of prior movie history.

The boundary is bounded by C p R ||g0||∞ e^−κθ T, since E c_{−T}²≤4||g0||∞² E Varπ h=O(R²)||g0||∞² using only actual radial moments. Choosing T=N log R/κθ for fixed sufficiently large N controls it by any desired polynomial power relative to a finite-power p,J scale. T is only an analytic decomposition of the original history, not another measured interval.

## 2. Direct joint return retains both measured factors

Because Γ(f)≤C(Z+R), true radial tail and w_t²≤1 give E[w_t² Γ(f)]≤CR(p²+e^−cR³) uniformly in t. Using the exact stationary original semigroup energy ∫₀∞EΓ(P_s g0)≤J²/2,
  **|2∫_{−T}^0 e^(κθ t) E[w_t Γ(f,F_t)]dt|
     ≤ C R^-1/2 (p+e^−c'R³) J.**
No volume-scale low innovation variance is required to pay this direct contribution.

The new mark innovation exact price is
  **| (1/√2)∫_{−T}^0e^(κθ t) E[v_t·H_t]dt |
     ≤ (p/√2)[∫_{−T}^0e^(2κθ t)E||H_t||²dt]^1/2.**
Thus a real source-specific true centered covariance gain energy O(J² R^{o(1)}) suffices for the full pJ subpower price; neither v nor H is replaced by the unconditional low drift. Exact auxiliary energy identity from the same actual c_t SDE:
  ½∫e^(2κθ t) E||H_t||²dt
    =E c_0²−e^−2κθT E c_{−T}²−2∫e^(2κθ t) E[c_t S_t]dt.
This may be useful to retain signed cancellations but is not yet a quantitative gain bound. In particular the third centered Covπ(δh δF,b_L) is physical and cannot be dropped.

## 3. Remaining scope, not a gate pass

Need bound actual signed ∫w Cov(F_t,R') and ∫w G_f·G_{F_t}, plus actual v·H as above. The direct p factor is now valid for arbitrary bounded original past movie marks, not only smooth single-frame marks, and no stationary rolling-mark drift/jump assumption is made. Still must relate weighted full low-history conditional covariance to original noisy common movie cut via between-history means; conditioning on latent history cannot replace original measured B. p,J physical finite-power nondegeneracy along critical family and full Jp comparison remain separate. No physical acquisition, no confirmation, no Phase04. Gate D unchanged.
