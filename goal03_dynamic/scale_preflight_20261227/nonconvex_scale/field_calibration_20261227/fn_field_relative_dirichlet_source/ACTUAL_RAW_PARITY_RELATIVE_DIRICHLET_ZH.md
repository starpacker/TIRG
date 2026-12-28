# 原 raw parity 第三模源的 relative Dirichlet 定价：真实传播 tangent 的直达 flux

固定原 actual sign generators、真实稳态、A 相机五帧，shared S=(a,b)，third partial detector Gaussian N_α, α∈(0,1) 是既有 noise 的数学拆分 (ACTUAL_CONDITIONAL_SIGNED_CURRENT_FLUX_ZH.md)。无新实际路径、无确认、无 Gaussian latent replacement。本报告将原 raw centered branch formula 推至任意 compact smooth third test φ，并对传播 tangent 项给出真正 relative Dirichlet flux，保留所有 scalar covariance/branch mismatch 余项。

## 1. 任意 third test 的独立 cut-state 延拓

固定 shared noisy value s，定义 m_S=(p_S+q_S)/2, r_S=(p_S−q_S)/(p_S+q_S), actual endpoint conditional partial densities p̃+,p̃−, m̃=(p̃++p̃−)/2。Raw centered formula 使用 full orientation mixture conditional expectation c^raw_φ=E_M[φ|S]，权重 π=(1+r_S)/2 而不是等权 m̃。对真实 detector likelihood K_S, test φ of entire third partial-noise movie U, raw Δ_cent=Δ(K_S φ(U))−c^raw_φ Δ(K_S). Exact normalization:
 **Δ_cent=m_S(1−r_S²) ∫φ(p̃+−p̃−).**
因此 root conditional KL 的 relative Dirichlet price 必须支付该真实 shared prior factor，不能误用 H_inc 已乘 prior 的分母。For fixed s, Gaussian detector implies p_S,q_S>0. No uniform lower or integrated bound presumed.

At one raw parity cut, actual opposite-sign forward semigroup arms L/R have shared likelihood h_L(x_L),h_R(x_R). Temporarily treat their initial cut states x_L,x_R independently; conditional arm path law weighted by own shared likelihood, concatenate third latent frames Z_T in original ordering, then add independent N_α to obtain U. Let
 R_φ(x_L,x_R)=E_branch[φ(U)|x_L,x_R,S=s].
For factorized φ_L φ_R, R_φ=r_Lr_R, ∇_{x_R}R_φ=r_L∇r_R etc. By linearity, approximation of arbitrary smooth compact test by product functions (or integration against product Gaussian kernel), raw centered first-derivative edge formula extends:
 **−½Σσ E_{ρ_s} h_Lh_R [(R_φ−c^raw_φ)Dσ + w_R·∇_{x_R}R_φ+w_L·∇_{x_L}R_φ] at x_L=x_R=X**,
 w_R=G+σH, w_L=−G+σH, Dσ=w_R·∇log h_R+w_L·∇log h_L.
Here G=∇log(ρ_s/μ_passive)=P_grad(d b1), H=∇d+dG from previous report; all are actual parity defect fields. For φ arbitrary, R_φ need not lie [0,1], but no sup φ used in the norm below. Constant φ gives R=c and gradients zero exactly, confirming removal of shared-only response.

## 2. Direct physical tangent term separates from centered shared Gaussian score

For one actual arm starting at x, tangent matrix J_t solves dJ_t/dt=Db_σ(X_t)J_t, J_0=I (additive noise). For direction w at cut, let dot Z_w be vector of observed third linear tangent rows C_T J_{t_i} w, zero on opposite arm, in fixed noise-white units. Actual shared likelihood directional score
 Q_w=∂_w log K_S^arm=Σ_i (s_i−C_S X_i)^T Γ_S^-1 C_S J_{t_i} w
using its physical per-frame Gaussian covariance. Quotient differentiation yields exact
 **∂_w R_φ=E[∇φ(U)·dot Z_w |x,S]+Cov(φ(U),Q_w |x,S).**       (2)
The former is actual propagated third tangent, the latter true centered shared conditioning effect. No independent derivative of shared density survives. Constant φ again zero. The detector gradient is in the true third partial-noise coordinates, not all hidden field directions.

Finite-R derivative legality without convexity: actual Fourier Galerkin quartic db contains −(u/2)P(φ_field²·). On finite real Fourier space, ∫φ_field² h²≥κ_R ||φ_field||²||h||² with κ_R>0 by compact unit spheres and nonzero trigonometric-polynomial product almost everywhere. Active symmetric derivative is at most C_R |g| ||φ_field||||h||² (finite Fourier Bernstein). Complete square against negative quartic derivative gives global upper sym Db≤M_R I with M_R finite even when r<0. Thus ||J_t||≤exp(M_R t) pointwise, difference quotients locally dominated; true finite-R polynomial moments and bounded Gaussian K_S derivatives justify tangent differentiation. M_R may grow severely; no uniform gap or useful critical tangent bound inferred. Direction fields w have finite-R polynomial growth by actual logtail/Fisher score bounds. 

## 3. Relative Dirichlet energy of actual tangent — no chord/no global field gap

For a fixed cut and σ, branch mass Zσ=E_{ρ_s}h_Lh_R, branch law νσ at cut with normalized weight ρ_s h_Lh_R/Zσ. Let Bσ include both independent conditional arms (given cut state) and their partial-noise third movie. Let m_B(u) denote actual third partial-noise branch marginal. Integrate direct part of (2) over branch:
 Zσ E_B[∇φ(U)·V]=∫∇φ(u)·j_tan(u) du,
 V=dot Z_{w_R}+dot Z_{w_L}, j_tan(u)=Zσ m_B(u) E_B[V|U=u].
This is a signed vector flux, no straight-line chord and no sup φ. Its exact relative Dirichlet price is
 **|∫∇φ·j_tan|≤sqrt(∫m̃|∇φ|²) sqrt(∫|j_tan|²/m̃)**,
 **∫|j_tan|²/m̃≤Zσ² E_B[ (m_B(U)/m̃(U)) |V|² ].**
Second inequality is conditional Jensen in actual branch law. If one could pay actual branch-to-endpoint marginal transfer m_B≤C m̃, only true directional tangent moment E_B|V|² and branch mass factor remain. No such uniform comparison presently established. Can retain exact relative pushforward flux instead, sum signed edge/endpoint fluxes before square and project out circulation as root's theorem. This avoids unnecessarily pricing all tangents unsigned.

The raw branch is not actual forward/reverse movie conditioned on S. The ratio m_B/m̃ is a necessary fee (unless direct signed cancellation of mixed flux can be shown), not silently one. Normalized conditional result divides every signed flux by m_S(1−r_S²) as in section1. This is a concrete relative Dirichlet interface for physical projected tangent row, independent of full-field Poincaré.

## 4. Scalar covariance and branch-to-endpoint mismatch: relative signed flux, not sup errors

Let Dσ as above, E_B Dσ=bar D. Its scalar source
 E_B[(φ(U)−c^raw_φ)Dσ]
 = Cov_B(φ(U),Dσ)+bar D (E_B φ−c^raw_φ).
The second term is branch-to-actual-endpoint-mixture mismatch; cannot delete. The same split applies to raw endpoint E_{ρ_s}d h_+^o(r_φ−c^raw_φ) (Dσ replaced with d, branch one arm). The covariance part and shared conditioning part of (2) are centered sources: Q_w−E[Q_w|x,S] has exactly zero conditional mean at cut, while Dσ−barD or d−E_B d is mean-zero under relevant branch. For any centered L on a branch with latent Z, independent copy (L',Z'), Gaussian detector smooth test identity gives
 E_B[L φ(U)] = ∫∇φ(y)·j_cov(y)dy,
 j_cov(y)=½ E[(L−L')(Z−Z') ∫_0^1 φ_α(y−Z'−t(Z−Z'))dt].
This is signed root-style chord flux with true branch source, not positive displacement cost. Conditional Q covariance can use independent copies given x before averaging cut states, retaining cancellations. For mismatch, use any coupling of branch latent Z and actual endpoint conditional mixture latent Z' (e.g. independent draws); difference E_Bφ−c^raw_φ has same chord flux with coefficient 1 instead of (L−L')/2. We must use the **raw prior-weighted true endpoint mixture** for Z' in this piece, not equal label mixture m̃; denominator for final relative energy remains m̃. All sources combine linearly with their actual signs before square/circulation projection. This is a completely explicit actual flux representation of each term but not yet an estimate of total scale.

## 5. Actual finite-R finite relative energy without gap: explicit exponential fee (not critical bound)

For any flux j(y)=E[V φ_α(y−Z)] (including integrating chord t as extra random variable), m̃(y)=E_endpoint φ_α(y−Z_e) with any true conditional partial endpoint latent mixture, define A=E[|V| exp(7||Z||²/(2α))]. Elementary Gaussian inequalities using ε=1/8 and δ=1/4 give
 ||j(y)|| ≤(2πα)^(-d_T/2)e^(−7||y||²/(16α)) A,
 m̃(y)≥(2πα)^(-d_T/2)e^(−5||y||²/(8α)−5 E||Z_e||²/(2α)).
Therefore direct integration yields
 **∫||j||²/m̃ ≤ 2^(d_T/2) A² exp(5 E||Z_e||²/(2α)).**      (3)
This applies to tangent with V=Zσ dot Z_w, and to each signed chord with intermediate Z_t=(1−t)Z'+tZ (||Z_t||²≤||Z||²+||Z'||²) and V source-weighted displacement. The estimate never uses sup φ; it pays true source vector strength in relative partial-density Dirichlet metric.

At fixed finite R and s, true stationary quartic tails and dissipative actual drift yield exponential moments of ||X_t||² for any finite parameter and any finite T from either ρ± or their mixture: apply actual L to exp(a||X||²), negative quartic dominates positive lower-degree drift/noise, get L exp(a||X||²)≤C_{R,a} exp(a||X||²), localize and integrate. This passes through bounded Gaussian shared likelihood weighting since branch normalizing mass positive for fixed s. For finitely many third frames Hölder gives every needed exp coefficient (noise-white units positive finite α,ν). Actual tangent bound above and true parity score fields polynomially bounded ensure moment A finite, Q_w factors polynomial at fixed s. G,H and log h_L/R derivatives are legitimate as weighted source fields: e.g. ∇log h is conditional mean Q direction from same tangent, so Jensen can bring it inside branch path exponential moment with ordinary polynomial factors; Cauchy/conditional Hölder used before state integration for separate conditional copies. Thus fixed-s/cut terms have finite relative price, no need global spectral gap. Finite cut interval and fixed positive h weights are continuous; on compact-in-time/s use bounded actual moment integrals. **No R or s uniform exponential norm claim.** Integrated P_B-weighted conditional KL may require more careful cancellation than (3), especially rare shared histories where m_S(1−r_S²) small.

As previous actual radial proof, white low moments currently not known subpower; (3) can be enormous even if all fixed moments bounded, let alone branching likelihood transfer. Main unpriced physical requirement is true projected tangent weighted by G,H, plus signed covariance and branch mismatch, in relative endpoint flux after sum; actual high shell Jacobian preconditioning alone doesn't give full trajectory tangent or conditioned ratio. If these fees collectively ≲ independent J_R p_R (P_B-weighted squared), root's split-noise theorem gives all A conditional KL upper. We did not infer this from finite-R finiteness or make a new experiment. Gate D not passed.

### Environment note
The initial save failed during exec-server executor-key recovery, and re-attaching the same cloud left an empty workspace. This report was reconstructed from current mathematical derivation, not from restored original source files. No old experiments were replayed; references identify previous independently reported proofs.
