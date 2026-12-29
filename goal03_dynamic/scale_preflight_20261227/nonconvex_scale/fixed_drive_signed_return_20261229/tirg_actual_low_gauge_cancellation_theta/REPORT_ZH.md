# 原 two-full-movie return：低已知增广的精确 gauge 抵消，移除 θ/u/g 放大的 cubic 源

继续原 actual continuous-low-history filter 与固定物理同号分支；h=∫eH²、l=∫eL²，非零固定真实 Fourier 方向 e，α=∇_L l=2P_L(eL)，f₀=h−l。此前 low-power gain 的 f_θ=f₀+(2θ/(σg))X_i 用于联合 drift/gain 重排。对真实 two full movie martingales U,W（积分原 detector noise），令 u_t=E[U|ℒ_t]，M_t=E[W|ℐ_t]，full martingale diffusion m_t，G_M=Cov_π(M_t,b_L)+2π m_L,t。目标 C_t=Cov_π(h,M_t) 不随添加任意低已知量而改。以下指出其 drift **也精确 gauge invariant**，因此不必单独支付曾出现的 θ amplified low cubic（R³ engineering 阶）的绝对值。

## 1. 一般低 gauge 恒等式（真实 joint signed 源）

对任意光滑低状态函数 χ(L)，f'=f+χ。条件中心相同。由于 Lχ=b_L·∇χ+Δ_Lχ，且 ∇χ 和 Δχ 都 low-history measurable，
    Covπ(M,Lχ)=∇χ·Covπ(M,b_L).
同时 direct martingale derivative 增量为 2∇χ·π m_L；G_f 增量 2∇χ。conditional covariance 漂移中三项增量的和
    ∇χ·Covπ(M,b_L)+2∇χ·πm_L−∇χ·G_M = 0
**逐时刻、逐真实低历史严格为零**。conditional covariance innovation H_t 中中心 f 不变，新增低 derivative ∇χ 与 M−πM 的 π 均值乘积亦零。故完整 marked return（包含 u_t 与 C_t 的 innovation cross）不受此 gauge 影响。不能先对三个新项取绝对值再分别定价。

取 χ=γ X_i, γ=2θ/(σg)。先前 R'_θ 的 θ 部分
    −θu C_i/(3σg)+2θ β_rest,i
      =γ[b_i+(K_i+r)X_i−σg β_HH,i].
使用 β_HH,i=(K*−K_i/2)h+R_K。于是其条件 covariance 中 −2θ(K*−K_i/2) C_t 移回 damping，−2θ R_K 改回 kinetic 原系数；γ b_i 就与 augmented direct term 和 gain shift 按上式精确抵消。低 known 线性项无条件 covariance。

## 2. 无 θ 的等价 actual return 源

原 true κ₀=2r+2K*≥16R²（K*=9R²，r≥−R²）。令 v_H=P_H(eH), v_L=P_L(eL)。直接
    L f₀ = −κ₀ h + R₀ + known low,
    R₀=−2R_K −(u/3)⟨v_H−v_L,φ³⟩+2σg⟨v_H−v_L,β⟩.
仍保留此前 exact bulk cancellation
    ⟨v_H−v_L,φ³⟩ =
    ∫e[H⁴+2LH³−2L³H−L⁴]−⟨Q_H(eH)−Q_L(eL),φ³⟩.
即所有 L²H² 全部仍消失；但不再含额外 amplified C_i 或 β_rest,i。known low 的 L-only quartic 贡献 Cov=0。
真实条件 gain G_f₀=Covπ(h,b_L)−2α，true two-movie covariance drifts
    S_t=Covπ(M_t,R₀)+2π(∇f₀·m_t)−½ G_f₀·G_M,
    dC_t=(-κ₀ C_t+S_t)dt+H_t dI/√2.
与之前 param θ 的整式完全等价（不是改变物理 θ 或修改 κ 接受条件）。上面的实际正向 mark product Itô 和 fast-martingale energy 不变；∇f₀ squared ≤CZ，所以 direct paid term 仍 O(R^-1/2 p_B J_B)。可以采用更大 deterministic κ₀ fast kernel，剩余项保持真实有号结构。

## 3. 真实 stationary variance 典型 coercivity（不自动给 time kernel）

从 v_L=X0 e+… 的 scalar 拆分，−2σg X0 β_HH,i 含
    −2σg X0(K*−K_i/2)h,
其余 −2σg X0 R_K 保留。于是 variance energy identity 的有效 scalar
    κ_eff=κ₀+2σg X0(K*−K_i/2).
在原保护 Z_L≤50R、|g|²=.0012/R 的事件，
    κ_eff/R² ≥16−18 sqrt(.0012×50)>11.59.
radial exponential tail 支付 bad event 如原 low-power proof。因此 stationary energy 可用
    11.59 R² E Varπ h +¼ E||Covπ(h,b_L)−2α||²
      ≤ O(R)+E Covπ(h,R₀''), 
其中 R₀'' 保留所有真剩余，未证明符号。较先前 θ=1/16 估计>6 有更大安全 margin，且不需单独付 θ cubic。对 time return 不得把随机 κ_eff 直接设为 deterministic 11.59R² 或忽略 C_t signed coefficient；使用上节 exact κ₀ 和真实 scalar remainder，或单独证明随机传播率。

此 gauge 不是新的物理定律，只是避免错误重复收费，实际可把原两电影 source ledger 缩减为 kinetic residual、bulk high quartic/odd cross、projector defect 和 active contrast。新 rare projected cubic energy 可对 remaining true projected tests 用同一 p weighting，但未裁剪 full source directional covariance 仍待证。没有完成 Gate D，未新增 physical sampling。
