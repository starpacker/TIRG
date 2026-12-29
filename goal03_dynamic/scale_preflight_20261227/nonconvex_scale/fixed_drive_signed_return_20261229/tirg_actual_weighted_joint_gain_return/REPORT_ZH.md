# Actual signed return with a measured small mark: preserve the p factor in the paid direct term

Original M1, actual same-sign stationary full low-history filter π. Extend the exact fast lag kernel after the low-power gain cancellation to a stationary low-history measurable mark. This is an analytical conditioning/weighting, not a modification of the original detector or a substitute for the noisy full-movie cut.

Use f=h−l+(2θ/(σg))Xi as before, ζ=−∇_L f low-known, Lf=−κθ h+R'+known, κθ≥14.875R² for θ=1/16; f−πf=h−πh. F_s=P_s g0 actual reached bounded smooth test. G_f=Covπ(h,b_L)−2ζ, G_s=Covπ(F_s,b_L)+2π∇_L F_s.

Let w_t be any stationary low-history adapted continuous semimartingale with |w|≤1, E w²≤p² and dw=a dt+v·dI, with the products below integrable. In particular w(L_t) smooth or a regular Gaussian-smoothed original single-frame mark qualifies. The full rolling movie needs its own valid mark dynamics (including frame boundaries); not assumed here. Define c_π(s)=Covπ(h,F_s), C_w(s)=E[w c_π(s)].

## 1. Exact weighted covariance drift retains the mark evolution

For f,F_s as fixed state functions, conditional covariance stochastic innovation coefficient is H_s/√2, where
  H_s=G_{fF_s}−πf G_s−πF_s G_f
     =Covπ((h−πh)(F_s−πF_s),b_L)+2π[(h−πh)∇_L F_s].
The other direct low derivative term 2π[(F_s−πF_s)∇_L f] vanishes since ∇_L f is low-known. The conditional covariance drift is
  Covπ(f,LF_s)+Covπ(F_s,Lf)+2πΓ(f,F_s)−½G_f·G_s.
Stationarity of w c_π(s), including its quadratic covariation, therefore gives
  C_w'(s)=κθ C_w(s)−S_w(s),
  **S_w(s)=E[w Covπ(F_s,R')]+2 E[w Γ(f,F_s)]−½ E[w G_f·G_s]
            +E[a c_π(s)]+(1/√2)E[v·H_s].**
The signs follow directly from the product Itô formula, no independence of mark and true conditional prediction. Consequently
  **C_w(τ)=∫_τ∞ exp[−κθ(s−τ)] S_w(s) ds.**
Boundedness at finite R follows from |w|≤1 and actual finite moments. If w is a smooth low-state function, a=Δ_L w+π b_L·∇_L w, v=√2 ∇_L w. One may not freeze w as a constant if these actual terms are nonzero. For a movie mark with jumps or history boundaries, this formula needs explicit corresponding jump/endpoint contributions; no assertion that they vanish.

## 2. Paid actual direct return retains the small measured mark norm

Pointwise Γ(f)≤C(Z+R), since f is the same quadratic/linear augmented observable and g²=.0012/R. True radial tail P(Z/R≥z)≤65 exp[−.01R³(z−40)] for z≥40. Splitting at 50R and using |w|≤1 gives
  **E[w² Γ(f)]≤C R(p²+e^(-cR³)).**
This is a joint bound, no factorizing an actual correlated weight and radial energy. With ∫₀∞ EΓ(F_s)ds=Varρ(g0)/2 and κθ≥cR²,
  |2∫_τ∞e^−κθ(s−τ) E[w Γ(f,F_s)] ds|
   ≤ C R^−1/2 (p+e^(-c'R³)) √Varρ(g0).
Thus if the real final test g0 is a marked directional prediction with L² norm at most J, this direct contribution is O(R^-1/2 p J)+exponentially small, rather than a bound losing the measurable p factor. No such J bound is asserted for arbitrary F; apply only to a genuinely normalized marked test.

## 3. Example of a valid original measured mark with controlled direct detector derivatives

For a fixed original single-frame linear Gaussian readout Y=D X_L+Σ^1/2 ε, ε standard, positive Σ, let a0(Y)∈[−1,1] be an actual measured sign mark with E a0²≤p². Take w(X_L)=E[a0(Y)|X_L], integrating only the original detector noise. Jensen gives E w²≤p² under true physical law. With T=Σ^−1/2 D, direct Gaussian derivative identities use no approximation to the physical law:
  ∇_L w=T^T E[ε a0(Y)|X_L],
  Δ_L w=E[(ε^T TT^T ε−tr(TT^T)) a0(Y)|X_L].
Cauchy gives
  E||∇_L w||²≤||T||_HS² p²,
  E|Δ_L w|²≤2||TT^T||_HS² p².
Therefore direct weight innovation v=√2∇w and diffusion drift have explicit genuine mark-scale prices, with their actual detector normalization factors (which must not be silently replaced by uniform constants). The predicted low physical drift π b_L·∇w and the third centered H_s pairing are not paid by these Gaussian derivatives.

## 4. Exact remaining scope

The actual full common movie weight needs the true stationary adapted representation or explicit cut/product evolution; and original noisy camera conditioning involves between-low-history means. The above is not permission to identify a stronger latent posterior mark with measured p_B. It gives a correct small-mark joint direct term and exact signs of every new weight fee; remaining source E[w Cov(F_s,R')], shifted gain pairing and marked evolution (a, v·H_s) need real physical estimates. Full Jp dominant power, original critical scale, all four lags and Gate D remain open. No physical acquisitions, no confirmation, no Phase04.
