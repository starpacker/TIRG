# Actual full B movie marks U and W: two martingale projections, both measured energies and exact hidden-pair return

Original real stationary M1, no new observations, same original B movie, fixed frames and fixed physical sign protocol. This generalizes the preceding finite-movie mark kernel in two ways: a mark may include future frames relative to the cut, and the second small directional factor may itself be a whole actual movie mark, rather than a single-state Markov test. Both rely on genuine conditional expectation, not identifying the latent low-history sign posterior with measured p_B.

Take a deterministic cut 0. Let U,W be two bounded measurable functions of the **actual original B film** (including any given earlier/later frames, with original independent detector noises). In the application U=E[σ|Y^B] and W=E[σ ε|Y^B], ε playback direction, under the prescribed actual mixture, so mixture E U²=p_B² and E W²≤J_B². Work within each fixed physical sign and playback arm; under equal four-arm mixture each arm's second moments are ≤4 times the corresponding mixture moment. In the following p²,J² are the actual arm moments, so constant factors suffice. The analysis never samples or reveals additional detector or latent data.

Let ℐ_t be the full physical latent diffusion past (detector noise integrated), ℒ_t the continuous actual low past. Set
  u_t=E[U|ℒ_t],   M_t=E[W|ℐ_t],   mbar_t=π_t M_t=E[W|ℒ_t].
These are bounded martingales on the finite negative-time interval, whether U,W are past or future film functions. In the full diffusion filtration use normalized Brownian representation dM_t=√2 m_H,t·dB_H+√2 m_L,t·dB_L. In the actual low filtration write du_t=v_t·dI_t, dmbar_t=G_M,t·dI_t/√2, with
  G_M=Covπ(M,b_L)+2π m_L.
One may keep any low-filtration orthogonal martingale component explicitly; it has zero cross-variation with the conditional filter innovation. On any interval [−T,0],
  **E∫||v||²≤p², E∫(||m_H||²+||m_L||²)≤J²/2,
     E∫||G_M||²≤2J², E u_t²≤p², |u_t|≤1.**
These are exact actual conditional martingale isometries, not a claim of small full physical drift variance or Gaussian posterior. Brownian representation is on the original finite-dimensional diffusion paths; external detector noise stays integrated so no detector sampling jumps are required in these filtrations.

## 1. Exact covariance filter with an adapted future-film prediction

Recall h=∫eH², l=∫eL², augmented f=h−l+2θXi/(σg), ∇_L f=−ζ low-known, Lf=−κθ h+R'+known, κθ≥14.875R². Define C_t=Covπ_t(h,M_t)=Covπ_t(f,M_t). This is an adapted path-functional prediction, not assumed a state function. The actual conditional expectation equation for an adapted full semimartingale X with drift a_X and normalized low diffusion coefficient d_X^L is
  dπ X=π a_X dt+[Covπ(X,b_L)+2π d_X^L]dI/√2.
It follows by the same observation-innovation projection (equivalently test against low predictable martingales); apply to f, M, and fM. In particular the drift of fM is M Lf+2∇f·m. Conditional covariance obeys exactly
  dC_t=(-κθ C_t+S_t)dt+H_t·dI/√2,
  S_t=Covπ(M_t,R')+2π(∇f·m_t)−½ G_f·G_M,
  H_t=Covπ((h−πh)(M_t−πM_t),b_L)+2π[(h−πh)m_L,t].
Again the extra term with ∇_L f vanishes as it is low-known. No martingale future-dependent coefficient was placed inside an Itô integral; M_t and m_t are adapted actual conditional predictions.

At cut, h is full-physical-past measurable, so C_0=Covπ_0(h,W) by tower, **even if W uses future or noisy frames**. E[U C_0]=E[u_0 C_0] by low-history measurability of C_0. Product Itô with actual u_t yields
  **E[U Covπ_0(h,W)]
    =e^(−κθT)E[u_{−T}C_{−T}]
     +∫_{−T}^0 e^(κθt)(E[u_t S_t]+E[v_t·H_t]/√2)dt.**
This identity is the particular weighted conditional covariance stated, not the different triple E[U(h−πh)(W−πW)] (which would also have a true conditional third moment).

## 2. Exact full-movie p_B J_B gain in the direct return

Actual radial tail and Γ(f)≤C(Z+R) imply E[u_t² Γ(f)]≤CR(p²+e^−cR³). The adapted martingale diffusion energy of M gives
  |2∫e^(κθt)E[u_t ∇f·m_t]dt|
   ≤2√[CR(p²+e^−cR³)] (2κθ)^−1/2 (J²/2)^1/2
   ≤ **C R^-1/2 (p+e^−c'R³) J.**
Thus this paid direct piece retains both genuinely measured whole-film posterior norms, not just a single-frame bound or hypothetical state predictor. The exponential initial boundary satisfies |E[u C]|≤C p R ||W||∞; choose analytic T=N logR/κθ to suppress it. T is not a new exposure or experiment.

The actual remaining u-weighted shifted gain has bound by the true L² pairing budget:
  |½∫e^(κθt)E[u G_f·G_M]dt|
  ≤ const J [∫e^(2κθt)E[u_t²||G_f||²]dt]^1/2.
A source-specific estimate on this weighted gain suffices; no unproved unconditional gain norm. Mark innovation price likewise
  |(1/√2)∫e^(κθt)E[v H]dt|≤(p/√2)[∫e^(2κθt)E||H||²]^(1/2).
Exact source energy identity for C as in preceding report gives ½∫e^(2κθt)E||H||²=E C_0²−e^−2κθT E C_−T²−2∫e^(2κθt)E C S. The residual Covπ(M,R') remains physical and must be paid, not inferred from the direct term.

This establishes an exact **two marked full-camera-film** conditional return for the high-pair source at any real cut, keeping the original U,W operational norms and actual filter. A primary next target is the signed weighted G_f/G_M and third centered H, and true nonlinear residual R', at the original fixed four lags. The between-low-history/noisy B conditioning and remaining common movie C_o+D_o decomposition are not resolved merely by this identity; nor is original finite-power critical p_B,J_B normalization. Gate D NOT PASS. No new physical acquisitions, confirmation, or Phase04.
