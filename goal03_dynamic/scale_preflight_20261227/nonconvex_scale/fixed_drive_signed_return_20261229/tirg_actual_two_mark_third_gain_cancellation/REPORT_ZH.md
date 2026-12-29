# Actual two film predictions: third central innovation cancels in matched conditional product

Original fixed-sign physical stationary diffusion and true full low-history filter. This extends the two-full-movie mark martingale return with an exact joint cancellation; it does not identify the original noisy common-movie C+D residual with this product without proof. No new acquisition.

Let U,W be actual bounded original film marks with arm L² norms ≤p,J. N_t=E[U|full physical past], M_t=E[W|full physical past], with detector noise integrated. Normalized full martingale diffusions √2 n,√2 m; πN=u, πM=v actual low conditional predictions. Low gains G_N=Covπ(N,b_L)+2π n_L and G_M analog, ∫E||G_N||²≤2p², ∫E||G_M||²≤2J². f=h−l+2θXi/(σg) augmented high-pair variable, Lf=−κθ h+R'+low-known, δf=f−πf=h−πh. Here δN=N−u, δM=M−v. Let c_N=π(δf δN), c_M=π(δf δM), k=π(δf δN δM). Define actual covariance gains
  H_{ab}=G_{ab}−πa G_b−πb G_a,
where G_{ab} is the low-filter innovation gain of the full semimartingale product ab; thus H_{ab}/√2 is the innovation coefficient of conditional Covπ(a,b). 

## 1. Exact third central drift with physical low-known affine forcing removed where applicable

For general adapted semimartingales a,b,c with full drifts A_a,A_b,A_c and normalized diffusion vectors d_a,d_b,d_c, conditional central third moment drift equals
  Σ_cyclic π[(A_a−π A_a)δb δc]
  +2 Σ_cyclic π[δa (d_b·d_c)]
  −½ Σ_cyclic G_a·H_{bc}.
This follows by expanding π(abc)−πaπ(bc)−πbπ(ac)−πcπ(ab)+2πaπbπc and applying the true filter product Itô formula. Its use with f,N,M is exact because N,M have zero full drift, f has the actual compensated Lf:
  drift(k)=−κθ k+π[(R'−πR')δNδM]
     +2π[δf n·m + δN ∇f·m + δM ∇f·n]
     −½[G_f·H_{NM}+G_N·H_{fM}+G_M·H_{fN}].
All low-known scalar forces vanish in R'−πR' as required. The covariance drifts are
  drift(c_M)=−κθ c_M+Covπ(M,R')+2π(∇f·m)−½G_f·G_M
and analogous c_N.

## 2. Paired cancellation of conditional mark-innovation with the third central term

The product uc_M has true quadratic covariation term +½ G_N·H_{fM}; the product vc_N similarly +½ G_M·H_{fN}. These exactly cancel the corresponding negative terms in drift(k). Thus for
  T=k+u c_M+v c_N = Covπ(f,N M),
  **drift(T)=−κθ T+Covπ(NM,R')
    +2π[δf n·m]+2π[∇f·(N m+M n)]
    −½ G_f·G_{NM}.**
The gain identity H_{NM}+u G_M+v G_N=G_{NM} is exact; it does not rely on conditional independence. In particular the previously unpaid mark innovation product in the weighted covariance uc_M is *not an independent cost* when the same k is present in a joint source; its cancellation must be retained. For one-sided combination k+u c_M only the G_N·H_{fM} cancellation applies, and the other third gain remains.

The two direct gradient terms retain pJ in the exponentially weighted return: e.g. E[N² Γ(f)]≤CR(p²+e^−cR³) by |N|≤1, original radial tail, E N²≤p². With ∫E||m||²≤J²/2, its contribution is O(R^-1/2 pJ)+rare, and similarly M n. This is on any analytic past interval ending at the actual cut. The quadratic bracket 2π[δf n·m] is genuine physical feedback, not canceled by this argument. Crude radial cost is of order R pJ (and rare tails require joint product-weight control); cannot label it small just from p,J martingale energies.

## 3. Carefully distinguish actual same-film product from product of conditional film predictions

Generally Q_t=E[UW|full physical past] ≠ N_t M_t: their conditional covariance includes shared future physics and original detector noise. At the cut
  Covπ(h,UW)=Covπ(h,Q_0)
             =Covπ(h,N_0M_0)+Covπ(h,Q_0−N_0M_0).
The second term cannot be ignored for actual same movie. Q_t is an actual martingale so its pure bracket drift is zero, but its L² norm is only bounded by min(p,J), not pJ; while E|Q_t|≤pJ, L¹ alone does not yield the quadratic return price. Keep this exact difference instead of making U,W independent artificial movies. Likewise the original noisy-common-film C_o+D_o decomposition still has the between-low-history mean terms; use this cancellation only when the joint source has precisely the above matched weights and central moment. No claim all remaining gains, conditional mean residual, product covariance or p_B J_B dominance solved. Gate D remains open; no new physical samples, confirmation or Phase04.
