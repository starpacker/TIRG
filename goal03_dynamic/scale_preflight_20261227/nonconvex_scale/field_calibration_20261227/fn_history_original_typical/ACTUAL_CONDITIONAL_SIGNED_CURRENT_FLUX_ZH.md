# 实际条件第三模的有号物理 current flux：先平均后平方，消去 shared score 与无效环流
2026-12-28。承接 ACTUAL_CONDITIONAL_CAMERA_TRANSPORT_ZH.md；raw latent W2 会把仅有 ε 质量交换的信号价格算成 O(|ε|)，而实际 noisy KL 可为 O(ε²)。下面给保留真实 conditional direction score 的另一条严格上包。拆分原已存在 Gaussian noise 仅是数学 convolution，不改变实验或新增任何采样。真实 fixed-drive 端点不变。

## 1. 同一实际 ρ 的 current homotopy 与真实 path score
固定有限 R 真实 L=Δ+b∇、倒向 L†、stationary ρ、v=b−∇logρ。采用数学 homotopy
 b_θ=∇logρ+θ v, θ∈[-1,1],
 Q_θ 为从同真实ρ出发的整条 latent path law。div(ρv)=0 保证每个 θ 同ρ（真实有限维光滑与不爆炸条件）。θ=+1 是原正向，−1 原倒向。中间数学 generators 非新物理参数。

真实 path directional score 在 θ 为
  S_θ=(1/√2)∫_0^T v(X_t)·dW_t^θ,
 diffusion √2 normalization. E S=0, E S²=T Eρ|v|²/2 <∞ (finite-R true current Fisher). 对任意 bounded path test F，∂θ E_Qθ F=E_Qθ F Sθ。
有限能量 justification：先在扰动方向使用有界截断 v_N，使标准 Girsanov derivative 有界积分；比较未截断 θ+ε stationary law 与 b_θ+ε v_N 的 law，有相同 initial ρ，local stopping/Girsanov entropy upper ≤ε² T Eρ|v−v_N|²/4。其 TV difference/|ε| 可由 Pinsker 并令 N→∞ 变零；S_N→S in L² via stochastic isometry。因 stationary energy 相同，Qθ 对 θ 在 TV Lipschitz（same entropy upper），故 bounded expectation 是 AC。此处不要求未截断指数矩的 Novikov 猜测。须在实际 finite-R nonexplosion、Girsanov localized law 合法条件下使用。没有 R-uniform score norm 假设。

## 2. 真实 conditional score 直接变成 signed Gaussian flux
B=s 是共享 a,b 的完整 noisy history，其 detector likelihood K_S(s|path) 与 θ 独立。Z 为 third 真实 latent movie noise-white coordinates。取数学 α∈(0,1)，将原第三 detector 的 N(0,I) 写作 N_α+N_{1−α} (相互独立)。partial density
 p̃_θ(z|s)=E_θ[φ_α(z−Z)|B=s].
Gaussian kernel K_S bounded, strictly positive; joint and marginal densities differentiable via preceding score identity for bounded test。conditional path score W_θ=S_θ−Eθ[S_θ|B=s]。由 quotient differentiation,
 **∂θ p̃_θ(z|s)=E_θ[W_θ φ_α(z−Z)|B=s].**
任何 B-measurable score 项严格消失，留下实际 conditional direction score 与第三 history 的 correlation。对 fixed s, pθ(B=s)>0 continuous on compact θ, min>0（不是 uniform lower）；因此 conditional first and second moments of S,Z integrable in θ by actual finite-R global moments and bounded K, AC 可积分。对 M_B-a.e. s 即足够。

取两个 iid copies (Z,W),(Z',W') under same actual θ & conditional s. Since E W=0,
 ∂θ p̃=½ E[(W−W')(φ_α(z−Z)−φ_α(z−Z'))|s].
Define signed candidate
 j_θ(z|s)=½ E[(W−W')(Z−Z')∫_0^1 φ_α(z−Z'−t(Z−Z'))dt |s].
Gaussian fundamental theorem gives **−div_z j_θ=∂θ p̃** (distributional). Integrating θ before square,
 j_s=∫_-1^1 j_θ dθ,  −div j_s=p̃_+−p̃_-.
Full physical path histories remain actual. This is neither a W2 coupling of forward/reverse endpoints nor an unsigned average of displacement². Score signs, true correlations and cancellation retained. If shared score is strong but constant conditional on B, exactly zero; if third conditional moment independent of W under true law, zero. No actual p_R or J_R defined through observed log score.

## 3. Split-noise signed flux bound (rigorously safe constant)
Let m̃=(p̃_++p̃_-)/2. For any flux j with above divergence and E=∫|j|²/m̃ finite, linear density path p_t=(1−t)p̃_-+t p̃_+≥2min(t,1−t)m̃. Reparametrize t(s)=2s² for s≤1/2, 1−2(1−s)² otherwise. Continuity path flux t'(s)j, with (t')²/(2min(t,1−t))=4 a.e. Dynamic transport action ≤4E, hence W2² of partial densities ≤4E. Remaining **original** independent Gaussian variance1−α then gives true conditional KL≤W2²/[2(1−α)]:
 **I_A ≤ I_ab + [2/(1−α)] E_{s~P_B} ∫|j_s(z)|²/m̃_s(z) dz.**
Finite second moments/finite flux energy at each s, measurable conditional choices; otherwise may be +∞ and bound not informative. No unconditional latent W2 comparison. This rigorous sufficient criterion admits genuine O(p²J²) if signed source average is O(pJ); it does not claim that rate.

## 4. Remove useless circulating part of the candidate exactly
Candidate j_s may contain a divergence-free component even when p̃_+=p̃_-; it would then overprice the true signal. Use Hilbert space L²(m̃^{-1};R^10) and closed subspace closure of m̃∇C_c^∞. Project j onto this subspace, j_min. Orthogonal component pairs zero with each ∇test, so divergence unchanged and norm nonincreasing. No Poincaré/Poisson closability across R required. Its energy is exactly the squared dual direction norm:
 E_min = sup_{ψ∈C_c^∞} {2∫ψ(p̃_+−p̃_-)-∫m̃ |∇ψ|²}
 (sign fixed by −div j=p̃_+−p̃_-).
If p̃_+=p̃_- (e.g. pure reversible limit or exact original A symmetry that identifies directions), E_min=0 even if raw j contains a loop. Thus averaging & projection eliminate both shared score directions and pure circulation that has no change in measured conditional density, not only in synthetic example. Equivalently sufficient actual conditional physical criterion: every smooth third partial-noise test φ has signed conditional expectation difference ≤s_R·sqrt(E_m̃|∇φ|²), with endpoint P_B-weighted s_R²≤p²J²ξ^{o(1)}. This controls all third response directions in a relative Dirichlet metric, not a selected witness.

## 5. Remaining physical proof
For original H=0 A's detector is invariant under combined spin/translation parity that exchanges physical ±g. The same transform applies to each θ current homotopy law, hence to conditional Z and score S in observed variables. Exact pure odd limit d=0 identifies forward and R-reflected reverse (previous actual parity Doob proof), pure gradient limit v=0 identifies original forward/reverse; E_min removes candidate circulation in both. However arbitrary finite nonzero d and v require quantitative **mixed signed current–parity** suppression in actual conditional law. Need true physical conditional correlation of W with Z and their θ/time integrals; not enough that mean v or high-shell power is small. The Gaussian kernel at any fixed α>0 is purely existing noise; cannot tune α by unknown held-out arrow. This route may be less conservative than raw W2 because signed cancellation precedes square; no actual E_min scale or independent p_R lower established. No new physical integration, no Gate D PASS.
