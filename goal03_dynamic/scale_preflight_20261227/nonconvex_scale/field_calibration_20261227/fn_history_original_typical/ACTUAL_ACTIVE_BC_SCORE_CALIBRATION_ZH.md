# 实际 active b,c 归一化功率的静态 Fisher 恒等式：不可逆概率流的必要校准项
2026-12-28。承接被动真实条件 Gibbs Schur/weighted power moment theorem。这一推导直接针对原 nonzero-g stationary density ρ，不把 passive high gap 迁移到 active；数学，无新采集。目的是辨识怎样的独立静态+current 校准才能付款 power propagation，而非声称已有这些量。

## 1. True active marginal score versus renormalized mass
用实正交 Fourier 坐标 q_i∈R² (cos,sin) 表示一复模式，S_i=|X_i|²=|q_i|²/2；P_i=Eρ S_i。L=Δ+b·∇，w=∇logρ，v=b−w，div(ρv)=0。真实 low marginal ρ_L 对 b,c 两模式各 global phase rotation 不变（two independent spatial translation phases，实际 detector不影响 latent）。其 score 对 i 为 −λ_i(S_b,S_c) q_i. 定义 C_i=Tr Covρ(w_i|X_L) true hidden conditional full-score fluctuation.
General marginal score Hessian identity (actual derivative of marginal density, not Gibbs):
 −Δ_i logρ_L = E[−div_i w_i|L]−C_i.
代 w=b−v；实际 drift 线性/质量+quartic 的 cosine-sine trace gives −div_i b_passive=2(K_i+r)+u Z. Actual active trace **strictly zero pointwise** on each complex pair:
 div_i b_active=2g∫∇φ·Σ_{j=cos,sin}e_j∇e_j=0,
 since Σe_j²=2. Uniform H derivative0. With r_eff=r+(u/2)E Z,
 **∂_{S_i}(S_i λ_i)=K_i+r_eff+(u/2)(E[Z|L]−EZ)+(1/2)E[div_i v_i|L]−C_i/2.**
This is actual identity. Unlike passive, current derivative generally has nonzero average per-mode; total sum E div v=0 but cannot use that to set each b,c block to0. At finite R actual smoothness/tails justify weak derivative/test cutoffs. Weighted current term also
 E[S_i div_i v_i]=−E[v_i·∇_i S_i]−E[S_i v_i·w_i]=−E[S_i v_i·w_i],
 since total real weighted div-free current gives E v·∇S_i=0. This is signed, not automatically positive.

Integrating true radial density in S_i yields E[S_i λ_i]=1, E[S_i² λ_i]=2P_i. For each conditional i multiply previous derivative by1 and S_i, integrate by parts (radial zero flux). Define δ_bare=K_i+r_eff−1/P_i and M2=E S_i²/P_i². Obtain two exact nonnegative quantities:
 **δ_i^score := δ_bare + (1/2)E div_i v_i
    = E[S_i(λ_i−1/P_i)²]+(1/2)E C_i ≥0,**
 **W_i^score := M2−2+P_i δ_bare+(u/2)Cov(Z,S_i)+(1/2)E[S_i div_i v_i]
    = E[S_i²(λ_i−1/P_i)²]+(1/2)E[S_i C_i] ≥0.**
Both are independently definable physical calibration combinations including actual current. They reduce to exact passive formulas at v=0. Static mean μX0, ξ/L and r_eff cannot fix E[S div v] or force C_i to be small. Nor can one infer current terms from global Fisher identity or the sum over all Fourier shells. They are precise missing actual directional conditions.

## 2. True actual symmetric power generator diagonal-error fee
Define symmetric stationary generator S_ρ=Δ+w·∇, actual T=v·∇, L=S_ρ+T. f_i=S_i/P_i−1, α_i=2/P_i. Project instantaneous symmetric source on low L:
 E[(S_ρ+α_i)f_i|L]=−(2/P_i)S_i(λ_i−1/P_i).
Hidden conditional variance of S_ρ f_i at fixed L = q_iᵀ Cov(w_i|L)q_i/P_i²≤(2/P_i²) S_i C_i. Without assuming conditional covariance isotropic, total variance split yields
  **||(S_ρ+α_i)f_i||²_{2,ρ} ≤4 W_i^score/P_i².**
Hence true symmetric semigroup K_t=e^{tSρ} (mathematical reference with exact actual ρ):
  ||K_h f_i−e^{−α_i h}f_i||₂≤√W_i^score (1−e^{−α_i h}).
No global gap, no Gaussian law. Full active P_h same stationary L² contraction gives bound with additional T f_i:
  ||P_h f_i−e^{−α_i h}f_i||₂
  ≤(√W_i^score +(P_i/2)||T f_i||₂)(1−e^{−α_i h}).
These are exact finite-h unsigned propagation fees; a small W only controls symmetric power propagation, not arrow. To preserve pure odd/v=0 cancellations, must use earlier pure-odd reference and weighted signed Duhamel for b,c (not simply combine full residuals in absolute norm and interpret resulting J² as leading). Actual current weighted trace E[S div v], high conditional score variance and true T power row all need physical relative bounds. This gives a concrete actual calibration target compatible with original fixed h=.004, but no existing data/cert establishes W^score∼p_R² or T∼J_R. No new runs or Gate D pass.

## 3. True initial parity-gradient source paid by W_i^score, and localized remaining propagation fee
Use same actual sign pair, ρ_s,d, V_s,V_a, C=V_s−dV_a, pure-odd reference Kσ=S_s+σVa∇. Exact δbσ=bσ−(w_s+σVa)=(wσ−w_s)+(C/(1+σd)), wσ=∇logρσ. Conditional sign mean of wσ at X equals w_s. Therefore for even, σ-independent f_i=S_i/P_i−1, the mean-square parity-gradient component is bounded by true symmetric residual variance:
 ½Σσ Eρσ |(wσ−w_s)·∇f_i|²
 ≤½Σσ Eρσ |(wσ+q_i/P_i)·∇f_i|²
 =½Σσ ||(S_{ρσ}+α_i)f_i||²
 ≤4 W_i^score/P_i².
W_i^score common by sign symmetry. This is a true conditional variance decomposition, not an assumption that score parity is small everywhere. For current defect part,
 ½Σσ Eρσ |C·∇f_i/(1+σd)|²
 =Eρ_s |C·∇f_i|²/(1−d²) =:D_i^cur.
Consequently initial actual difference source satisfies
 R_{δ,i}:=[½Σσ ||δbσ·∇f_i||²]^{1/2}
 ≤2√W_i^score/P_i+√D_i^cur.
Both terms are explicit physical calibration requirements. Strict rho positivity ensures denominator positive pointwise; no uniform bound d away from1 presumed. D_i^cur is actual projected parity-current defect, not full-field current.

Moreover mixture symmetric residual ||(S_s+α)f_i||²≤4W_i^score/P_i² by same conditional sign Jensen. Thus true pure-odd reference initial diagonal residual R_{K,σ}=||(Kσ+α)f_i||₂,ρs ≤2√W_i^score/P_i+||Va∇f_i||₂,s. Do not assume it zero. Let w_t=Kσ_t f_i−e^{−αt} f_i. True energy forcing plus contraction (no global gap) gives
 ||w_t||₂≤R_K(1−e^{−αt})/α,
 ∫₀ʰ E_s(w_t)dt ≤ R_K² (1−e^{−αh})²/(2α²)
by integrating energy and bounding forcing pairing with that L² displacement.

In actual one-arm difference Δ=Pσ_t f_i−Kσ_t f_i, split true driven source
 δbσ·∇Kσ_t f_i=e^{−αt}δbσ·∇f_i + δbσ·∇w_t.
First force actual L² norm R_{δ,σ}, not high generator derivative; the corresponding Δ0 energy ≤R_{δ,σ}²(1−e^{−αh})²/(2α²) by same stationary contraction. If one can price relative form **only on deviation w_t**
 ||δbσ·∇w_t||_{H^-1(ρσ)}≤p_dev √E_{ρσ}(w_t),
 then true forced-energy bound and ρσ≤2ρ_s give ∫Eρσ(Δ1)≤ p_dev² R_K²(1−e^{−αh})²/α². Thus
 sqrt(∫₀ʰ Eρσ(Δ)^{}dt) ≤ (1−e^{−αh})/α [R_{δ,σ}/√2 + p_dev R_K].
Plug into actual finite-h signed Dirichlet propagation (ACTUAL_BC_WEIGHTED_DIRICHLET_PROPAGATION_ZH.md). This explicitly moves difficult relative form from full reference power to its deviation, and replaces initial parity-gradient absolute residual by true W_i^score and D_i^cur. Only when these actual quantities have correctly independently matched p_R scale, and deviation term is also small, does it pay Jp. In particular p_dev·R_K may still contain J-order residue and hence J² competing arrow; actual sign/conditional transfer needed. This is not a proof from static r_eff or ξ alone. No new physical samples.

### 4. A necessary measured obstruction to an OU-like diagonal power price
By exact E[S_i²λ_i]=2P_i, Cauchy in actual distribution gives
 (2−M2_i)² = |E[(S_i/P_i)²(P_i λ_i−1)]|²
 ≤ M2_i E[S_i²(λ_i−1/P_i)²] ≤ M2_i W_i^score.
Thus **W_i^score ≥(M2_i−2)²/M2_i**. No source evolution assumed. A critical interacting normalized mode whose fourth moment stays a fixed distance from Gaussian M2=2 cannot have W_i^score=o(1); the sufficient diagonal approximation fee from §2–3 may therefore fail to track a vanishing p_R even if actual signed power arrow has Jp suppression. This emphasizes use of true pure-odd Kσ / true interacting reference rather than assuming Gaussian-like diagonal damping. We do not assert actual critical M2≠2 without proof; it is an independently measurable necessary condition for this particular fee, not a counterexample to user’s Jp statement.
