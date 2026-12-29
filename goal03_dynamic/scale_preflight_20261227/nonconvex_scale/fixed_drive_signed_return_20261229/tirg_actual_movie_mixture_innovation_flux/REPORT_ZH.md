# Actual finite-drive movie signed flux under its own mixture: label innovation and coupled physical tangent (no hybrid density ratio)

Original physical stationary M1, original fixed drive signs s and playback ε independent fair labels, original noisy camera at fixed times. This gives an exact candidate H^-1 transport flux for the **actual forward/reverse mixture itself**, not a switched/interpolated path law that would require an unproved density-ratio comparison. It extends the detector negative-Sobolev transport criterion. No new experiment or observed hidden state.

For labels l=(s,ε), let b_l be actual forward b_s or actual stationary adjoint b_s† at ε± respectively. At finite R both are smooth physical drifts with invariant density ρ_s; all retain the original cutoff. On the full physical *presented* latent path, let ℒ_t be its continuous state history and π_l(t)=Pr(l|ℒ_t). Initial X0∼(ρ_++ρ_-)/2 and π_(s,ε)(0)=ρ_s(X0)/(2(ρ_+(X0)+ρ_-(X0))); playback posterior initially zero by stationarity. Given history, mean drift bbar=Σπ_l b_l(X).

The actual finite-label likelihood filter has the coupled innovation representation
  **dX=bbar(X,π) dt+√2 dI,**
  **dπ_l=(π_l/√2)(b_l−bbar)·dI.**
Here I is Brownian in full presented-history filtration, including initial state. This is exactly the randomized original physical label mixture law (usual finite-hypothesis Girsanov filter with static hidden label), not an additional dynamics hypothesis. Coefficients may be localized to compact physical state sets for all tangent/Itô manipulations; simplex preserved by actual posterior. At fixed R probability scores smooth. Passing stopped derivative formulas below requires actual integrability; no R-uniform tangent bound is assumed.

Define label martingales d_t=E[ε|ℒ_t], u_t=E[s|ℒ_t], w_t=E[sε|ℒ_t]. In normalized innovation,
  d d_t=k_ε·dI,   k_ε=Cov_{π_t}(ε,b_l)/√2,
and similarly k_s,k_{sε}. d_0=0, so E∫||k_ε||²≤1.

## 1. Exact Malliavin dual candidate for true latent film flux

Let latent camera film Xfilm=(D_j X_{t_j}) in original detector whitening, including only actual camera coordinates (fixed linear maps D_j). Let m be its actual four-label mixture marginal and ν its half forward/reverse signed marginal. For any smooth bounded test F(Xfilm),
  ∫F dν=E[ε F]=E[d_T F]=E[F∫₀ᵀ k_ε·dI].
The integrand is adapted in the true mixture innovation filtration. Use Malliavin duality on this Brownian representation (condition on initial X0; coefficients locally smooth, localize). Let ℐ^X_{t_j,τ} denote the Malliavin derivative of X_{t_j} with respect to I_τ in the *coupled (X,π) system*, a physical-coordinate-by-noise matrix. It vanishes for τ>t_j. Chain rule gives
  **∫F dν=E Σ_j ∇_j F(Xfilm)·∫₀^{t_j} D_j ℐ^X_{t_j,τ} k_ε(τ)dτ.**
Thus the actual candidate flux in the exact same film mixture is
  **w_j(Xfilm)=E[∫₀^{t_j}D_j ℐ^X_{t_j,τ} k_ε(τ)dτ | Xfilm]**.
Whenever these terms integrable, ν=−div(m w) weakly; finite L² owes true paired tangent and conditional projection. By the negative-Sobolev detector transport result, actual ||w||_{L²(m)}≤p_B J_B R^{o(1)} would pay both observed H and KL, with no normalized latent tail or hybrid-to-endpoint density ratio. Contrast a Duhamel path that switches physical drift and may be much larger than the endpoint mixture; this innovation representation already uses the correct m.

The tangent is of the augmented system: it includes derivative of bbar in π, label drift differences, and derivatives of true adjoint scores. Replacing it by the fixed-sign physical flow or dropping π derivative is not valid. Initial camera frame contributes no stochastic flux component; initial physical law independent of ε, as required. A pathwise local version exists via smooth stopped coefficients; actual global L² at fixed finite R, much less a critical bound, must be checked before using the transport inequality. No unconditional hidden gain norm identified with measured J_B.

## 2. Exact label product residual in the same flux

For each time, ε=s(sε). Conditional product expansion gives
  **k_ε = u_t k_{sε}+w_t k_s+
     (1/√2)Cov_{π_t}((s−u_t)(sε−w_t),b_l).**
Moreover c_t=d_t−u_t w_t satisfies
  dc_t=[k_ε−u_t k_{sε}−w_t k_s]·dI−k_s·k_{sε} dt.
This identifies the intrinsic third label-force covariance in the flux and true cross bracket (not a generic high-high Fourier projection error). u_t,w_t are full physical-history label posteriors, not the observed whole-film p_B,J_B, so the displayed product is not itself a measured-scale bound. To transfer requires true conditional projection to original B film and control of hidden residual; no hidden sign saturation is equated with measured p_B.

For explicit physical parity, write actual b_(s,ε)=S_e+s S_o+ε v_e+sε v_o, S_s=(b_s+b_s†)/2 and v_s=(b_s−b_s†)/2, e/o denote sign average/difference. Then exact Cov_pi(ε,b_l)=(w−du)S_o+(1−d²)v_e+(u−dw)v_o; the even physical current v_e and mixed conditional label response remain. Neither the sign-symmetric stationary mean nor full current norm alone proves the measured product scaling.

This supplies a new actual nonperturbative full-film flux criterion (coupled posterior innovation plus Malliavin tangent). The main remaining task is its **observed conditional L² flux** in actual normalization, or another signed source with the same negative norm. No claim the condition is already met, no new physical acquisition, confirmation or Phase04; Gate D open.
