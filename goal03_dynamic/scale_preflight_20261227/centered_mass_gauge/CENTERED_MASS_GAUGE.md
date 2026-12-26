# Hidden zero-mode translation gauge for mass sensitivity and the sign-posterior term

Original 123-mode finite box, fixed nonzero-mode camera and noise, local conservative mass parameter ρ at 0. No correlation-length scan, confirmation, or new camera KL endpoint.

## 1. Exact nuisance translation

For drive sign σ=±, choose a differentiable deterministic hidden translation Y=X−σ c(ρ)e0 with c(0)=b=.824. Camera observables are unchanged for every ρ, and reversal commutes with the shift. Write c'=dc/dρ|0. At nominal parameter the centered drift is b_e+σG (FINITE_DRIVE_CENTERED_CLOCK.md). Its derivative is conservative:
    ∂ρ b_σ^c = −∇[A_e(Y)+σ A_o(Y)],
    A_e=(1+bc')||Y||²/2,
    A_o=[b+c'(1+b²/2)] Y0 + c'∫Y³/6.
This follows directly from ∂ρ b^c=−X+σc' DB_σ(X)e0 and DB_σ e0=−e0−ΠX²/2. The invariant centered mass score is h_σ^c=h_σ(X)+σ c' ∂0 log μ_σ(X).

Let J0=DB_+ e0. The full shifted path mass Fisher is
    E(h+c' ∂0 log μ)² + (T/2) E||−X+c' J0||².
Its value is an upper on the actual camera mass Fisher, since the camera map is independent of this shift. Different c' are distinct lifts and must not be mixed when retaining paired signed residuals.

With h=−A+μA+k (A=||X||²/2), previous actual score-correction energy K=||∇k||₂ upper, integration by parts gives μ(−A)∂0 log μ=μX0. For c'≤0, a strict upper is therefore
    ||h+c'∂0 log μ||₂ ≤ sqrt(sd(A)²+2c' μX0_lower+c'² I0_upper)+K.
The alternate bound sqrt(||h||₂²+2c'(μX0_lower−K)+c'² I0_upper) uses μ h∂0 log μ=μX0−μ∂0 k. Take min. We calculated original exact polynomial moments for score0_model=−q0 y0+G0 with actual residual s0≤.006555104; thus ||∂0 log μ||₂≤2.366091. μX0≥.5774447 by the verified original Gaussian density radius. The actual −X+c'J0 polynomial is evaluated in signed full Fourier masses, not by triangle.

Best scanned c'=−.10 gives full path Fisher ≤1.546659458 versus previous 1.647859669 (additional 6.14% reduction). This is a real original nominal physical auxiliary bound. It is not a uniform scale-range price. The cancellation-optimal c' below gives a worse Fisher 1.802491404; do not combine the best denominator gauge with its sign-score residuals without an explicit transfer.

## 2. Sign-odd potential and the conditional score

Because Y is centered, choose c'_* = −b/(1+b²/2+Σq_i^-1/2)=−.277062446897. This makes the entire linear Wick component of A_o exactly vanish. Only the cubic Wick part remains. In centered coordinates, for time direction ε=±, the full mass score decomposes as
    S_{σ,ε}= C_e(Y)+σ E_o(Y)+[k_σ^c(Y0)+k_σ^c(YT)]/2
                         + ε [k_σ^c(Y0)−k_σ^c(YT)]/2,
    E_o=−(A_o(Y0)+A_o(YT))/2 + (1/2)∫ S_o(Y)dt,
    S_o=Δ A_o+∇A_o·b_e+∇A_e·G.
C_e is common sign-even/time-even and includes the corresponding even polynomial endpoint and drift terms. Constants absorbed in C_e are exactly common across the signs. The shifted endpoint correction differs from original k by c'(g F_active,0−σ v_σ,0), up to a common constant. This follows by differentiating the shift and adding the conservative perturbation potential; only the nonconservative zero-mode drift remains. The centered polynomial of g F_active,0−v_+,0 is Σ J_i :y_i y_-i: + P0+S0 minus its Gaussian constant, plus unknown s0. Its true L2 upper is .041721 (including s0), polynomial L4 .070667 (excluding s0). Thus the individual shifted time-arrow endpoint derivative is bounded by .1064462 (the previous unshifted .083328 is better for that separate gauge).

Exact signed centered Wick evaluation gives ||A_o||₂≤.093360502, ||A_o||₄≤.283026864, ||S_o||₂≤8.062717056, ||S_o||₄≤23.711168990. Hence ||E_o||₂≤.157862238, ||E_o||₄≤.472716216. The polynomial S_o contains linear, cubic and quintic ordinary terms; the quintic coefficient retains the actual projected pair momentum cutoff, not the unrestricted real-space Y⁵. Independent direct full-cutoff FFT on 12 sparse fields matches the source to 1.34e−15. All true-law transfers use the already verified density radius for centered μ_+, and parity for μ_−.

## 3. Exact sign-posterior derivative and remaining gap

At fixed centered latent movie Y, m_σ=(p_σ+q_σ)/2, x_σ=(p_σ−q_σ)/(p_σ+q_σ), λ_σ=m_σ/(m_++m_-), x=Σ λ x_σ. If E_σ=(S_{σ,+}+S_{σ,−})/2 and O_σ=(S_{σ,+}−S_{σ,−})/2, differentiating the exact posterior gives
    x' = E_λ[(1−x x_σ) O_σ] + Cov_λ(x_σ,E_σ).
The common C_e cancels in the covariance exactly. No score under one sign is evaluated with the other sign's moment bound: all weighted conditional terms are expectations in the true mixture, with λ_σ selecting its own component.

For W=Var_λ(x_σ), 0≤W≤1 and E_m W≤J_single ≤ I_full,sign/2=T μ|v|²/2 ≤.01227683 by previous explicit current moments and score ball. Cauchy bounds covariance square by W E_λ residual². The polynomial odd part can use E W²≤E W and its fourth moment, giving root cost .1638692 including translation radial polynomial. The stationary correction k has H¹ bound K, and original drift curvature implies actual μ log-Sobolev Ent(k²)≤2K² (gradient semigroup Cauchy and entropy dissipation). This also holds for k at either endpoint under the full stationary mixture, because the two signs have identical k² laws. For any λ>0 and W∈[0,1], the entropy inequality gives
    E W k² ≤ [2K²+K² log(1+E W (exp(λ)−1))]/λ.
Endpoint averaging and sign averaging preserve the bound, no unknown k fourth moment. This gives .35540564 root fee, plus .00181618 unknown translated score term. The first O contribution costs ≤.1064462 by |1−x xσ|≤2. Overall generic sign-mixture signed derivative norm upper .62753719: **too loose for the weak A camera**. This is a nonuniform overlap-safe certificate and negative precision screen, not a camera endpoint. Do not spend replacements on the same unconditional bound.

Actual camera projection further has x_C=E_m[x|C] and
    x_C'=E_m[x'+(x−x_C)m'/m | C].
The next substantive task is to price these projected signed terms (common time-even score covariance and actual residual subtraction), retaining cancellation. A possible second route is to certify centered static odd density/posterior using the existing signed stationary Galerkin density constraints before charging sign changes. No Gate D change, no critical exponent claim.
