# 原 b,c even power detector：实际 Gaussian 噪声导数、Laguerre contraction 与每帧可达切向价格

Pure mathematics, frozen original h=.004 5-frame noisy powers (or bounded deterministic characteristic pushforward), actual stationary λ,θ homotopy and normalized sequential tangents previously derived. No physical integration/paths/data, no old 512 rerun, no confirmation. Detector Gaussian is genuine physical noise, NOT Gaussian replacement for latent active dynamics. All state/path conditional expectations actual intermediate laws. Result conditional on actual reached tangent moments/domain, not uniform critical Jp proof.

## 1. Exact noncentral-power detector derivatives as orthogonal conditional expectation

For circular complex Gaussian detector of variance ν=E|η|², corrected gain (or absorb gain into clean S), actual clean complex mode X and S=|X|², noisy power R=|Y|²≥0. Normalize r=R/ν, λ_d=S/ν≥0. True detector conditional density
    g_{λd}(r)=exp(−r−λd) I_0(2√(λd r)).
Exact compound-Poisson representation: r=E0+Σ_{j=1}^{N_λd} E_j, E_j iid Exp(1), N_λd~Poisson(λd). Let K_λ denote convolution with sum (excluding E0), a Markov semigroup in λ≥0. g_λ=K_λ g_0. Expand at λ=0 gives
    ∂^m_λ g_λ=K_λ[(-1)^m L_m(r)e^-r],
where L_m generalized Laguerre α=0, norm1 orthonormal in Exp(1). E.g. first r−1, second 1−2r+r²/2. This is exact including S=0 via right derivative (analytic series), no inverse power. Conditional base variable E0 given r after independent noncentral addition gives derivative ratio
    (∂^m_S g)/g = ν^-m E[(-1)^m L_m(E0)|r].
For independent b,c detector channels, products of these basis polynomials orthonormal under independent base Exp variables; vector conditional expectation contraction gives for any coefficients c_α indexed by finite multi-index α=(α_b,α_c), fixed latent S,
   **∫ g_S(y) |Σ_α c_α (∂_S^α g_S)/g_S|² dy ≤Σ_α c_α² ∏_i ν_i^{-2α_i}.**
This includes α=0 (constant), first, second and mixed derivatives jointly. No Gaussian comparison to latent state, no lower bound on S or inverse radial singularity. Also individual Lp derivative ratio ≤ν^-m ||L_m(E0)||_p from conditional Jensen, all fixed p finite. For m=1,p=4, E|E0−1|^4=9 gives L4 constant √3/ν. Mixed channel multiindex product analogous. Detector gain correction must match actual readout; if Y=gain X+η, use S=|gain X|² and ν actual, derivatives below include respective radial gain². Subsequent deterministic bounded characteristic or power-bin pushforward further contracts conditional scores.

## 2. Actual predictive tangent representation from common-noise flow and posterior weights

Fix intermediate homotopy (λ,θ) and observed history. Use same Brownian noise as mathematical parameterization; true path flow differentiability localized on compact, no actual trajectory integration here. Initial X0 drawn current actual ρσλ, initial sensitivity of stationary law represented by weight Wλ,0^−=σ d(X0)/(1+σλd(X0)), Wθ,0^−=Wλθ,0^−=0; initial state tangents Uλ=Uθ=Uλθ=0. For interval with smooth drift b, a derivative F_a=∂_a b, C=∂λθ b, pathwise tangent ODE
    U'_a=Db U_a+F_a,
    U'λθ=Db Uλθ+D²b[Uλ,Uθ]+D Fλ Uθ+D Fθ Uλ+C.
Here D b etc denote state derivatives, not diffusion scalar D. These are deterministic sensitivities along actual random path, not an assertion of uniform contraction. At prediction normalized history distribution, represent signed filter tangent by weighted transport: for smooth compact f,
    ∂_a π^- f=E[W_a f + D f·U_a |past],
    ∂λθ π^- f=E[Wλθ f+Wλ Df·Uθ+Wθ Df·Uλ+Df·Uλθ+D²f(Uλ,Uθ)|past].
Proof differentiate pathwise expectation wrt parameter using fixed noise variables and initial density/observation weights; conditioning normalization included in W. Thus E[W_a|past]=E[Wλθ|past]=0. Not independently chosen transport nor full latent Fisher assumption. Prediction evolves U and keeps weights (new noise independent); observation updates weights via exact formulas below. If flow/density parameter derivative only localized, use formulas for truncated tests and require finite moments/limit; no uniform bias claim.

For actual clean power S_i=(x_i²+y_i²)/2 in real orthonormal coordinate convention, define radial tangent
    A_{i,a}=D S_i·U_a,
    A_{i,λθ}=D S_i·Uλθ + D²S_i(Uλ,Uθ)
              =radial cross-state derivative plus real two-coordinate Uλ_i·Uθ_i.
First derivative tangential to phase orbit contributes exactly zero. Second derivative includes tangent×tangent even if each radial first derivative zero; cannot drop. Include gain factors if needed. Let t_i=(∂_{S_i}g)/g, t_{ij}=(∂_{S_i}∂_{S_j}g)/g; at actual frame
    ℓ_a^det=Σ_i A_{i,a} t_i,
    ℓλθ^det=Σ_i A_{i,λθ}t_i+Σ_{ij}A_{i,λ}A_{j,θ}t_{ij}.
These total detector derivatives along reachable actual latent sensitivity. Then normalized predictive weight update after frame y, with actual observed scores s_a,z as previous sequential filter:
    W_a^+=W_a^-+ℓ_a^det−s_{a,k},
    Wλθ^+=Wλθ^-+Wλ^-ℓθ^det+Wθ^-ℓλ^det+ℓλθ^det
             −sλ,k(Wθ^-+ℓθ^det)−sθ,k(Wλ^-+ℓλ^det)
             +2sλ,k sθ,k−z_k.
Pathwise U itself unchanged by observation weighting (posterior distribution changes); means of new weights exactly zero by score normalization. This is a direct sensitivity version of previous signed measure update, accounts for both mixed derivative of posterior denominator and history. No independent frame assumption.

## 3. Actual reachable projected per-frame L² fee, with no noise denominator growth

Given past, detector depends ONLY on clean S=(S_b,S_c), so before current observation replace every coefficient by conditional expectation given S,past. For example \bar W_a=E[W_a|S,past], \bar A_{i,a}=E[A_{i,a}|S,past]. Define
 B_i=Wλ A_{i,θ}+Wθ A_{i,λ}+A_{i,λθ},
 B_{ii}=A_{i,λ}A_{i,θ}, B_{ij}=A_{i,λ}A_{j,θ}+A_{j,λ}A_{i,θ} for i<j.
Each bar conditional on actual clean S & past; do NOT replace bar of product by product of bars. Tangent conditional covariance remains. Direct observed score and mixed score exact
    s_{a,k}=E[\bar W_a+Σ_i \bar A_{i,a} t_i |past,Y_k],
    z_k=E[\bar Wλθ+Σ_i \bar B_i t_i+Σ_i \bar B_ii t_ii+Σ_{i<j}\bar B_ij t_ij|past,Y_k].
Use conditional Jensen over latent S and actual independent detector followed by §1 orthogonal contraction. For fixed past, legitimate exact **reachable** per-frame bound:
    E[s_{a,k}²|past] ≤ E[\bar W_a²+Σ_i \bar A_{i,a}²/ν_i² |past],
    E[z_k²|past] ≤ E[\bar Wλθ²+Σ_i \bar B_i²/ν_i²
                +Σ_i \bar B_ii²/ν_i⁴+Σ_{i<j}\bar B_ij²/(ν_i²ν_j²) |past].
No global latent Fisher, no unbounded likelihood inverse, no S^-1. Combine i,j coefficient before norm: physical mixed-direction cancellation preserved. For first score need L4 to price mixed innovation products; conditional Minkowski and derivative L4 give
    ||s_{a,k}||_{L4(Y|past)} ≤ ||\bar W_a||_{L4(S|past)}+√3 Σ_i ν_i^-1||\bar A_{i,a}||_{L4(S|past)}.
Alternatively directly price actual conditional products/covariation of scores. Constant weight term can be further projected through detector separately: ||E[\bar W|Y,past]||₂, so when detector erases that direction no penalty; joint Laguerre bound is a conservative useful sufficient estimate. These are true per-frame likelihood innovations, apply to last four reached frames as in ACTUAL_EVEN_FRAME_MIXED_SCORE_INNOVATIONS_ZH.md. Subsequence nested bounded characteristic only contracts.

## 4. Exact parity cancellations and unpaid physical amplitude

Initial frame: Wλ odd under inversion and actual ρσλ(1+...) weighting combines numerator σρ_s d, so conditional projection onto even clean S is exactly ZERO for all λ; U=0, θ and mixed weights0, giving observed first/mixed scores0, not merely norm bound. Hidden Wλ may persist. At λ=θ=0 base generator even and pure even observations, first drift sources even vector (Dσ∇d,σV_a), sensitivity vector under field inversion even, while D S odd, hence A_i,a odd; associated first W_a odd. Projection to clean S and actual past even ⇒ \bar W_a=\bar A_i,a=0, all first per-frame innovations zero exactly. Mixed coefficients are even and need not vanish; their conditional covariance is physical higher-order direction, not generic noise fee. At finite actual λ=1 parity no longer zeroes individual reachable weights; common b,c even camera still equal pure-odd edge time reversal as before.

To close fixed-gap p_R J_R bound, must price these actual **clean-power conditional** radial/weight amplitudes under reached history (not full-field U norm or raw score). Previous shell clamped gradient gaps/current Fisher and static moments don't control U_{λθ} in true full nonlinear flow or posterior weight mixed history. In particular weights Wλ encode hidden stationary sign posterior and detector-history residual; even if immediate projected Wλ zero initially, later prediction can rotate it into observed directions. No conditional Gaussian detector proof alone guarantees it stays small. The exact per-frame formulas isolate where actual K_t-type triple/cross conditional moments enter, and give checkable sufficient source costs for mixed sqrt-likelihood rectangle. Independent physical p_R,J_R normalization and endpoint domains/tail conversion still required; no critical scaling claimed. No new integration, Gate D unchanged.
