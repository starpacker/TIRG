# Actual same-film product: H¹ martingale control retains p_B J_B, bypasses separate triple innovation and bracket

Original M1, same actual B film and its true measured bounded U,W (e.g. posterior U=E[σ|Y^B], W=E[σε|Y^B]). This is a further alternative to splitting their two conditional predictions. It is strictly an actual same-film product covariance result, not an assertion that every C_o+D_o term is such a covariance. No acquisition or change of camera.

Within a fixed original arm let |U|,|W|≤1, EU²≤p², EW²≤J², ε=E|UW|≤pJ. For ε=0 all product terms vanish; otherwise ε≤1. Take
  Q_t=E[UW|full physical past], π_t Q_t=E[UW|actual full low past].
The film may include both past and future frames at the cut. Detector noise is integrated; U,W need not be independent and Q_t is not replaced by E[U|past]E[W|past]. Q and πQ are true bounded continuous martingales in their respective finite diffusion filtrations. Normalize dQ=√2 q·dB, dπQ=G_Q·dI/√2, so G_Q=Covπ(Q,b_L)+2π q_L. They have the ordinary finite L² energy, but their product L² norm may be only min(p,J), not pJ.

## 1. Exact product H¹ budget from actual L¹, with a logarithmic fee

By conditional Jensen both |Q| and |πQ| have terminal L¹ ≤ε and pointwise ≤1. Doob's weak-L¹ maximal inequality on [−T,0] gives P(sup |Q|>x)≤min(1,ε/x) and similarly πQ. Integration:
  E sup |Q|, E sup |πQ| ≤ ε[1+log(1/ε)].
Continuous martingale Burkholder–Davis–Gundy at p=1, applied to increments from −T, therefore yields the actual square-function bounds
  **E(∫||q||²dt)^1/2 + E(∫||G_Q||²dt)^1/2
      ≤ C ε[1+log(1/ε)].**
This is a legitimate L¹ square-function result, not an L² bound on UW. For ε≤pJ≤1, the right side ≤C pJ[1+log(1/(pJ))], by monotonicity of x(1+log(1/x)). If pJ has finite-power lower along the physical critical family, this is pJ R^{o(1)}. No signed label cancellation is required for this bound.

## 2. Actual fast path radial envelope

Write Z=||φ||² and z=Z/R. Earlier original actual generator inequality LZ≤54R³+2R²Z−.1R Z², Γ(Z)=4Z, and true stationary tail P(z≥x)≤65 exp[−.01 R³(x−40)] for x≥40. For F=exp(.005 R² Z), exact
  LF/F≤.005 R⁵[54+(2+.02)z−.1z²].
Bracket is negative for z≥40. Hence globally LF≤C R⁵ exp(.2R³), while stationary EF≤C exp(.2R³) by the earlier tail with the larger exponent. Stop at the first z≥50 while in [−T,0]. Optional expectation gives
  **P(sup_[−T,0] z≥50)≤C (1+T R⁵) exp(−.05R³).**
T=N logR/κθ is just an analytic fast past window. This is a true physical path event, not a union bound over a new simulation. Localize with bounded stops and use nonnegative F; all finite-R moments are confined.

## 3. Actual same-film product covariance: no separate mark/triple bracket

Use f=h−l+2θXi/(σg), Lf=−κθ h+R'+low-known, κθ≥14.875R², Γ(f)≤C(Z+R). The true conditional covariance C_t=Covπ_t(h,Q_t) has drift
  −κθ C_t+Covπ(Q_t,R')+2π(∇f·q_t)−½ G_f·G_Q.
At the cut C_0=Covπ_0(h,UW) by tower even if the film extends beyond it. Taking expectations and integrating gives
  **E Covπ_0(h,UW)=e^(−κθT) E C_−T
       +∫_{−T}^0 e^(κθt){E Covπ(Q_t,R')+2 E∇f·q_t−½ E G_f·G_Q}dt.**
No added weight martingale, no mark evolution drift, no explicit Cov(δh δM,b_L) third gain, and no bracket n·m from multiplying conditional mark predictions. Those would be needed for a split-product source, not this exact same-film product covariance. The original noisy common-film conditional mean residual is still a different source and must be tracked separately.

The actual direct product return satisfies
  |2∫e^(κθt) E ∇f·q_t dt|
  ≤2 E[(∫e^(2κθt)Γ(f)dt)^1/2 (∫||q||²dt)^1/2].
On the safe actual path event sup Z≤50R, the first factor ≤C√(R/κθ)≤C R^-1/2. Pay the second with section 1. On the rare event, Cauchy using true stationary radial second moment yields E[1_rare∫e^(2κθt)Γ(f)dt]≤C R κθ^-1 P(rare)^1/2, while E∫||q||²≤1/2. Thus
  **direct product return ≤ C R^-1/2 p J[1+log(1/(pJ))]+e^(−cR³) (up to polynomial constants).**
This is a strict pJ-compatible bound for the actual same movie product, even when its L² is not pJ. The initial boundary E C_−T is at most O(R ε)+exp-tail by |h|≤C Z, conditional Jensen and L¹≤ε, or the crude O(R) bound times the chosen exponential; choose N to suppress any fixed finite-power normalization.

Remaining signed physical product residuals: ∫ E Covπ(Q,R') and ∫ E G_f·G_Q. The same H¹ budget for G_Q may pay the latter if its paired actual shifted high gain has a source-specific path bound, but no such bound follows merely from radial energy. Need exact relation of original C_o+D_o to this product covariance at the original noisy cut, and all remaining sources and critical p_B,J_B normalization. The direct return is now paid without the false step ||UW||₂≤pJ. Gate D unchanged, no data/confirmation/Phase04.
