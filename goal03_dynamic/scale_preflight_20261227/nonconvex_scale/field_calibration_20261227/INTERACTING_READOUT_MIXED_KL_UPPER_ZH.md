# 相互作用 Gibbs 校准族：同预算可逆读出混合使 A 的 KL 上界严格为 (jp)²

**数学控制族，不是对原冻结物理 M1 的替换、更不是新采样。** 在实际任意有限 R 的偶被动 μ∝e^(−U) 上，选明确可构造的 linear antisymmetric Gaussian Hodge 2-form B，经真 μ 加权散度定义 V=δ_μ B（非局域、可含四次多项式）。因为 δμ²=0，V 是真无散；B 的线性系数与原 quadratic active curl 的高斯投影匹配。该 V 与原真实弱 Hodge 投影未必相等，不能从相同 curl 宣称动力学相同。

令 L_j=L0+j V·∇，固定原 A 三个复数无噪低模 O(X)；以能量型数学读出 E(X)=−½ P_nonzero(φ²) 加同样归一化，定义同预算控制读出 O+pE+原 Gaussian detector。p 是**观测切向**，不会增加输出维度或观测帧数，也不允许实际替换冻结相机。它和真 Hodge 势能 p 不同，需要以后由物理 RG 场映射建立等价。

## 1. 非爆炸、stationary 和全历史选择规则

B 反对称、线性，V=div B−B∇U（符号可整体重定向 j）。虽然 V 最高 degree4，V·∇U=(div B)·∇U，B 梯度项抵消。U 有 quartic coercivity，L_j U=ΔU−|∇U|²+j(div B)·∇U，后项被 −|∇U|² 支配，因此有非爆炸及 invariant μ；在有限截断正则情形，独立噪声下 stationary realization 存在。所有固定阶 polynomial moments 有限，这是完整真实 interacting Gibbs。

R=场反号×πe_x 平移，μ 不变，R*V=−V，O∘R=O，E∘R=−E。真反向 L_j†=L_−j。独立 Gaussian 噪声白化后，A 的 forward law F(j,p) 满足 F(j,p)=F(−j,−p)，reverse F(−j,p)=F(j,−p)。方向差对 j、p 分别奇。p=0 时全历史严格零，j=0 时基准可逆。

## 2. 真实相互作用路径 common-noise coupling

取 X^+ 与 X^-，相同 μ 初值和相同 Brownian noise，分别 drift b0±jV；各边 stationary μ。设 Δ=X^+−X^-。由于 Hess U≥r，Dini 导数满足
  d|Δ|/dt ≤ L|Δ|+|j|(|V(X^+)|+|V(X^-)|), L=max(0,−r)。
由 Minkowski 和 μ stationary，对于任意固定有限 q，
  ||Δ_t||_q ≤ 2 |j| ||V||_{Lq(μ)} t exp(Lt)。
**不需要 V 全局 Lipschitz**，也不需要高阶 Girsanov 的指数矩。这是真实非凸被动漂移的稳定性估计。

线性 O 给 ΔO=O(X^+)−O(X^-)=O_{L4}(j)。E 为二次读出，|E(X)−E(Y)|≤C(|X|+|Y|)|X−Y|，由 Hölder 及 μ 矩得 ΔE=O_{L2}(j)。ΣE=E(X^+)+E(X^-) 的 L4 有界。将固定有限帧数与各读数噪声白化矩阵合并仍成立。有限截断中常数可显式由 μ 多项式矩、V norm、相机 gain 与 L 决定，尚未证明它随 critical scale 一致。

## 3. Gaussian mixture inequality 不要求底层场 Gaussian

R 对称性允许在同一耦合的 X± 条件下写正反观测为等权两高斯平移。给定 path pair，正向中心和半差
 a=(O_++O_-)/2+p(E_+−E_-)/2,
 s=(O_+−O_-)/2+p(E_++E_-)/2.
反向（调换混合标签不影响概率律）c=(O_++O_-)/2−p(E_+−E_-)/2,
 v=(O_+−O_-)/2−p(E_++E_-)/2.
这里 O,E 已按同一 detector noise 白化。已有 Gaussian mixture inequality
 D(Γ(a,s)||Γ(c,v))≤|a−c|²/2+||ssᵀ−vvᵀ||_F²/4
（协作者 TIRG_Phase03_theta 的混合不等式，源包已归档）仅条件噪声 Gaussian，不要求真实路径 Gaussian。故先取 joint path-pair 上条件 KL 区域，数据处理到电影 marginal：
 I_A(j,p) ≤ (p²/2) E||ΔE||² + (p²/4) E||ΔO||²||ΣE||²
          ≤ C_R,T (jp)²。
**在真实相互作用控制族中，不存在纯 j² 或纯 p² 项；整部五帧 KL 上界确为 mixed squared。** 有下界需要 actual mixed score projection 非零；即时三点或四点 derivative 非零仍不直接是原帧距的下界。没有证实 C_R,T 的临界尺度上界一致，也没有物理 RG p 的非零匹配。上式绝不能被解读为原 frozen M1 的 I_A upper 已完成。

## 4. 混合有界特征测试的真 interacting formula

令 M_V=1/2∫V∘dX（纯 J 的平稳 path derivative score，actual μ）；对 fixed detector-whitened k，Gaussian noise 积分给
 ∂_j ∂_p [φ_forward(k)−φ_reverse(k)]|0
   =2i exp(−|k|²/2) E_0[M_V (k·E) exp(i k·O)].
这在真实 interacting Gibbs 上是精确公式，不需求 ∂p stationary density（p 在这一数学控制族仅改读出）。对已有 frozen characteristic test 只需按其 fixed linear coefficients 组合。可将 M_V 与测试的配对写为实际 passive semigroup 的 Duhamel 和 detector multiplication，避免新物理数据。

与上一份真 Hodge 双场势能混合的精确 score 廓清：原 physical p 在 RG 中可能表现为 energy readout field redefinition，或带随同漂移/噪声/记忆修正。因此两条控制族都是明确的理论校准，真正原创结论要求将其中的 mixed amplitude 延伸到原三维固定信号的 projected path law，证实 nonzero limit 和所有竞争算符尾部。此上界为这个目标提供真实相互作用的数学支点，而非凭 Gaussian 假设外推。
