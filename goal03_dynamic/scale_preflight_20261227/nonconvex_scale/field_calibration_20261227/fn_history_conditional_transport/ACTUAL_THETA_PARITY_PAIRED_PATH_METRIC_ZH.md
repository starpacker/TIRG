# 实际 θ-current 条件 flux 的奇偶配对：点态抵消、真实 JS metric 与局部 score

2026-12-28。原 actual +drive steady、A/B 共用 noisy history B、第三 latent/partial detector Z，原五帧固定。无物理积分、无确认集。补充 root ACTUAL_CONDITIONAL_SIGNED_CURRENT_FLUX_ZH.md。

## 1. Pure odd case d=0 的点态 flux cancellation

实际 b±=b0±b1, ρ±，ρ_s=(ρ++ρ−)/2，d=(ρ+−ρ−)/(2ρ_s)。真 vσ=bσ−∇logρσ，V_s=(ρ+v++ρ−v−)/(2ρ_s), V_a=(ρ+v+−ρ−v−)/(2ρ_s)，皆 div_ρs-free。R 原 field flip×half translation，R_* b+=b−，R_*ρ+=ρ−、R_*v+=v−；原 A 的 B,Z 皆 R-fixed。真实 mathematical current homotopy Qθ^σ stationary ρσ, bθ^σ=∇logρσ+θvσ。True score Sθ^σ=1/√2∫vσ·dWθ^σ（finite-R localization 为 root 已证），Wθ=Sθ−E[Sθ|B=b]。

d=0 则 ρ+=ρ−=ρ_s；V_s=P_sol(d b1)=0⇒b0=∇logρ_s、v+=b1,v−=−b1。R_*Qθ^+=Q−θ^+；在反射 Brownian 下 Itô score Sθ^+ 映为 −S−θ^+，B noisy likelihood、真实 Z 不变，故给定 B 后 centered scores W 精确变号。Root iid candidate
 jθ(z|b)=½E[(W−W′)(Z−Z′)∫₀¹φα(z−Z′−t(Z−Z′))dt|B=b].
R 对两 copies, W−W′ 变号而 Z,Z′ 与 Gaussian kernel 不变：
 **jθ(z|b)+j−θ(z|b)=0 pointwise**（regular conditional a.e.; positive Gaussian B likelihood allows common version）。并非仅 divergence 或 Hodge projection 消除。Pure gradient reversible v=0 时 score=0。无需弱 drive 或取 h→0。

## 2. d≠0 actual paired path metric and finite-R domains

令 Pθ=Qθ^+，Qhatθ=R_*Q−θ^+=Q−θ^−（后二者的 A/B observed laws 相同）。实际 paired drift difference
 Δb=bθ^+−b−θ^−=2[∇d+θ C]/(1−d²), C=V_s−dV_a.
不能直接将此式的 hidden denominator 假定有统一下界。两 stationary densities ρ±。Set Mθ=(Pθ+Qhatθ)/2, hidden constant label ℓ=±1, a_t=E_M[ℓ|X path through t], a0=d(X0). Under innovation Brownian, mixture predictive drift bbar=(bP+bQ)/2+a_t Δb/2; exact binary filter
 da_t=(1−a_t²)Δb(X_t)/(2√2)·dWbar.
Derivation via bounded/local Girsanov and Bayes: stop on compact state balls where true smooth drifts and densities bounded, stop label posterior away from ±1. Both true finite-R homotopy laws nonexplosive under original stationary initialization, so stopped paths exhaust horizon; local equivalence extends by countable compact exhaustion. No global density ratio bound/Novikov assumption.

H(a)=½[(1+a)log(1+a)+(1−a)log(1−a)]∈[0,log2], H''=1/(1−a²). Itô expected stopped identity then dominated convergence on bounded H and monotone nonnegative time integrand yields
 JS(Pθ,Qhatθ)=E H(a_T)
 = JS(ρ+,ρ−)+(1/16)E_M∫₀ᵀ (1−a_t²)|Δb|² dt.
Because both laws stationary, E[a_t|X_t]=d(X_t); Jensen E[1−a_t²|X_t]≤1−d². Define
 I_d=Eρ_s |∇d|²/(1−d²), E_def=Eρ_s |C|²/(1−d²).
Actual finite weighted energies: write wσ=∇logρσ, a±=(1±d)/2. ∇d=(1−d²)(w+−w−)/2, C=(1−d²)(v++v−)/2; I_d is true weighted conditional variance of wσ, E_def of σvσ, each bounded by average stationary Fisher/current energies. Finite-R no uniform rho ratio. Cross integral ∫ρ_s C·∇d/(1−d²)=0: replace denominator 1−d²+ε, split Vs and Va term into gradients of smooth bounded primitives with derivatives 1/(1−d²+ε), d/(1−d²+ε). True weighted divergence zero, spatial cutoff then remove. Combined integrability and dominated limit by √(I_d E_def) Cauchy; no assumption of separate integrability at ε=0.
Thus strict **JS(Pθ,Qhatθ)≤JS(ρ+,ρ−)+T/4 (I_d+θ² E_def)**.
T=4h original engineering time. This is actual paired path metric, not a stationary density comparator. At d=0 all terms zero. For d≠0 global hidden I_d and JS_0 may be large even when physical p_R small; θ=0 paired hidden laws may differ while visible laws identical. Not a p_R bound and no product inference.

## 3. Local conditional projected score metric, non-circular sufficient conditions

For paired conditional laws P,Q on path given B=b, scores W_P=Sθ^+−E_P[Sθ^+|B], W_Q=−S−θ^−−E_Q[−S−θ^−|B]. The raw paired flux difference jθ+j−θ=j(P,W_P)−j(Q,W_Q). Because kernel K_z uses only Z,Z′, exactly replace both scores by projected w_P(Z)=E_P[W_P|B,Z], w_Q similarly; conditional shared score erased. Thus work on true third latent history law P_Z|B,Q_Z|B (not hidden action). Common λ=P_Z|B+Q_Z|B. Pair vectors r_P=√(dP_Z/dλ)⊗√(dP_Z/dλ), r_Q similarly; a_P=(w_P−w_P′)r_P, a_Q likewise. Norms L²(λ²). Define K_z=(Z−Z′)∫₀¹φα(z−Z′−t(Z−Z′))dt. Then exact
 jθ+j−θ=½∫K_z(a_P r_P−a_Q r_Q)dλ²
 =¼∫K_z[(a_P−a_Q)(r_P+r_Q)+(a_P+a_Q)(r_P−r_Q)]dλ².
Use original ENDPOINT partial density m̃_b=(p̃_+1+p̃_−1)/2, not intermediate θ mixture. Put
 C0²=∫ dz/m̃_b ∫λ² |K_z|²(r_P+r_Q)²,
 C1²=∫ dz/m̃_b ∫λ² |K_z|²(a_P+a_Q)².
Exact Hilbert Cauchy/Minkowski:
 **||jθ+j−θ||_{m̃_b^-1}≤¼[C0||a_P−a_Q||₂+C1||r_P−r_Q||₂].**
Flux integration over θ∈[0,1] before squared energy. Sufficient if actual physical independent J_R,p_R yield C0 subpower, C1=J_R subpower, local conditional Hellinger ||r_P−r_Q||=p_R subpower, local score tangent mismatch ||a_P−a_Q||≤p_R J_R subpower, with products paid in original endpoint P_B weighted squared norm after θ integration. Kernel constants and score projection conditions are independent of selected A witness. They may be ∞ without additional bounds. Mere small law discrepancy and current amplitude do not imply small tangent mismatch; derivatives of close families can differ (no theorem by JS alone). No full rho ratio used.

Endpoint relative comparison: for h²(P,Q)=∫(√p−√q)², A=∫√pq, pair r distances satisfy ||r_P−r_Q||²=2(1−A²)≤2h²(P,Q). Unconditional paired laws over (B,Z) obey exact
 ∫√(P_B Q_B) h²(P_Z|B,Q_Z|B) dB =h²(P_BZ,Q_BZ)−h²(P_B,Q_B)
 ≤h²(full paired paths)≤4 JS(full paired paths),
 by Hellinger contraction through actual detector and triangle via mixture. This geometric prior weighting needs no density ratio. Also true JS chain with conditional prior r_b=P_B/(P_B+Q_B) gives E_(M_B) r_b(1−r_b) h² conditional≤JS(full)−JS(P_B,Q_B), weighted Hellinger triangle. Neither geometric nor prior-weighted conditional metric can silently be upgraded to original endpoint P_B weighting over rare B. Root's flux bound requires genuine relative endpoint cost, not a generic global path JS.

Conclusion: pure odd raw flux pointwise cancellation rigorous; actual d≠0 nonsingular paired path JS and local projected score relative weighting explicit. Missing local p×J conditional tangent estimate and rare B/kernel fees, plus independent static p_R and actual J_R matching. No K factor or Gate D PASS. No physical integrations.
