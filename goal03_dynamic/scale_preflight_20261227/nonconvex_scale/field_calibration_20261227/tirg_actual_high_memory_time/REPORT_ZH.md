# 真相互作用被动基点：高条件压缩 memory 的严格一阶时间矩，而非 Gaussian 替换

对象是实际 Galerkin quartic Gibbs 被动基点 μ∝exp(−U)，允许真实 r_R<0、u_R>0，只要求高块 κ_min=η_R=min_{k∈T}(K_k+r_R)>0。原实际 active 固定驱动与确认仍独立。本定理从真实条件高 Hessian 得到有号高传播的相对价格，直接支持 fixed h=.004 单高 bubble 瞬时化的数学机制，但不假定真正 active conditional BL。

## 1. 真 Q 压缩高块的谱

定义 P=Eμ[·|低坐标]，Q=I−P。由于对高坐标 Hess_T U≥η_R I，条件 Brascamp–Lieb 对任意 w 给

    ||Qw||² ≤ η_R^-1 ||∇_T w||².

因此限制到 Q L² 的闭 Dirichlet form E(w)=Eμ|∇w|²、域 Q∩H¹(μ)，其 Friedrichs generator H_Q≥η_R。注意这不是把全局低临界 gap 假设为正的统一常数。

密度与域：紧支撑光滑 φ 可用 φ−(Pφ/Pψ_n)ψ_n 严格条件中心化，ψ_n 是高坐标递增至1之紧支撑光滑 cutoff。Pψ_n>0 光滑，Pφ 在低坐标紧支撑；在紧低域 Pψ_n→1 一致（条件 Gibbs 积分连续及单调性），故该修正趋 Qφ 于 L²。Q-form 域在 Q L² 稠密，闭性来自 Q 闭和真实 Dirichlet form 闭。记 S_Q(t)=exp(−t H_Q)，即实际被动 generator 在该条件高子空间的 form compression，不是 Markov conditional path，也不等同完整 e^{tL} 在 Q 的投影。

## 2. 任意有号高源的时间矩

对 F,G∈Q 的真实相对 H^-1 form dual，f=H_Q^-1/2 F、g=H_Q^-1/2 G∈L²，定义 k(t)=⟨F,S_Q(t)G⟩=⟨f,H_Q S_Q(t)g⟩，t>0。谱 Cauchy 与 ∫₀∞ λe^(-λt)dt=1，∫₀∞tλe^(-λt)dt=1/λ 给

    ∫₀∞ |k(t)|dt ≤ ||F||_-1,Q ||G||_-1,Q,
    ∫₀∞ t |k(t)|dt ≤ η_R^-1 ||F||_-1,Q ||G||_-1,Q,
    ∫_h∞ |k(t)|dt ≤ e^(-η_R h) ||F||_-1,Q ||G||_-1,Q.

全积分 ∫₀∞k=⟨F,H_Q^-1 G⟩ 保持有号，不要改成绝对值。对固定原 h、任意 Lipschitz 低传播测试时权 w，

    |∫₀ʰ w(t)k(t)dt − w(0)⟨F,H_Q^-1 G⟩|
    ≤ [Lip(w)/η_R + |w(0)| e^(-η_R h)] ||F||_-1,Q ||G||_-1,Q.

也可逐一对固定有限 rank 低 source 展开求和。若真实低 source 随 t 变化，则需自己的相对 H^-1 Lipschitz 界，不能把低过程视作独立。等效缩短高 bubble 只对该真实 Q compression；若 full propagator 有反复 P/Q feedback，须在 Mori/Feshbach 账本中保留每个转移，而非把原 P_t 换为 S_Q。

## 3. 弱物理 J 的高二插入：对称部分精确不进 signed numerator

在真被动 Gibbs half-density 获得 A=B+T，B=−½Lχ 实乘法自伴，T=(V−∇χ)·∇ 是实际一阶 solenoidal skew。对低 f,g 定义 B_f=Q B f, T_f=Q T f 等（若只知 form，则按 dual）。这条高 bubble 的中心二插入核

    ⟨f, A Q S_Q(t) Q A g⟩
      = ⟨B_f−T_f, S_Q(t)(B_g+T_g)⟩.

注意左臂 A†=B−T。交换 f,g 后 BB、TT 完全抵消；剩余有号核是

    2[⟨B_f,S_Q(t)T_g⟩−⟨T_f,S_Q(t)B_g⟩].

因此固定 h 的该项的**瞬时**有号 coefficient 是
    2[⟨B_f,H_Q^-1 T_g⟩−⟨T_f,H_Q^-1 B_g⟩],
而延迟修正的绝对 L¹ 时间矩 ≤2 η_R^-1 (||B_f||_-1,Q ||T_g||_-1,Q+||T_f||_-1,Q ||B_g||_-1,Q)。

如果真实物理族 safe 高 κ≥cR²（例如固定 UV 且 r_R/R² 未使选定高壳失稳），此高延迟相对缩小 O(R^-2)，且固定 h=.004 的尾巴指数小。这里没有用 Gaussian Wick 或低全局 gap。不能从 B/χ 的静态物理单探针补偿推出两相对 norm 或 mixed signed overlap 是 p_R；瞬时反对称项仍可能是 J²，尤其 conditional quadratic gauge 不等于真实固定噪声模型的可逆重整化。真正 active r/u 下的完整 Hodge/score propagation 也不自动满足 selfadjoint Q。仍需真实归一化 source norms、instantaneous skew term 与其余 f/g 端点/低高混合的有号联合界，方可连接 Gate D。

## 4. 原尺度提醒（没有新物理积分）

原 R3 被动 r=1, h=.004 时 K*=54,72,81 对应 η=55,73,82，ηh=.220,.292,.328；固定 h 尾巴在这个小盒并不小。临界族的 O(R^-2) 只有在独立 physical high-gap 条件满足且 source 归一化被证明时成立，不能用 R3 数值外推。原 active 512/512 预算保持已封存，Gate D NOT PASS。
