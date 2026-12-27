# 交互作用为何可能区分 A/B：第一个四次顶点与 UV 壳审计
2026-12-28 上海。纯 Fourier/Wick 确定性代数，无新增物理采集，也没有使用 R6 留出。原零场离散 MH 与独立共轭场连续协议不混用。

## 1. 正规化的四次被动相互作用插入

Gaussian 对照的固定 OU rates a_k=K_k+m、C_k=a_k^-1。令 Q=-1/6 Σ_{k+l+m=p}:φ_k φ_l φ_m: ∂_{φ_p}，即真实 quartic drift 加 Gaussian Hartree 质量反项，令 V 是实际零模均值补偿的二次主动 Fourier vertex。注意 Q 是置换对称 Wick 四次势的梯度，不人为选 A 或 B 的结构。参考 L=L0+uQ+gV 的形式微扰，u 与 g 均可形式变化，不能把它当作实际相互作用强度 u~1–1.67 下的截断解。令 R=-L0^-1 于 Gaussian 中心函数，则稳态中心递推的**形式系数**为
    E_{u,g} h = E0 h + E_{u,g} (uQ+gV) R h.
上一轮 OU Poisson 控制 ψ0 使 h0=f L0 c−c L0 f=L0 ψ0，故 signed static skew
    J=E_{u,g}(u r_Q+g r_V)，r_Y=fYc-cYf−Yψ0。
只保留与对称性相容的项：
- B：一阶 g 系数 E0 r_V；g u 系数 E0[Q R r_V + V R r_Q]。
- A：二阶 g² 系数 E0 V R r_V；g² u 系数 E0[Q R V R r_V + V R Q R r_V + V R V R r_Q]。

实际 Gaussian Wick 中，E0 of V W_m 只有中性 degree3 非零；E0 of Q W_m 只有中性 degree4 非零。特别有
    E0 Q R W_(p1...p4) = −∏ C_pk （四模电荷和为零）。
这是同一正规四次势的 Gibbs susceptibility，不是独立拟合系数。程序由普通 Fourier pair/triple convolution 和 Wick product cross-contraction 生成所有允许项。四次 Q 的被动平衡恒等式 E0 r_Q=E0 Q R r_Q=0 对全部相机/pair 验证；三尺度基准 A/B 与上一轮独立 Wick 程序逐点一致到约浮点舍入。所有三个 mixed 贡献悬挂，非物理样本。

## 2. 结果：非高斯相互作用从第一顶点开始确实区分两者
计算 d/du log(||J_A/g²||₂ / ||J_B/g||₂²)，仅在 u=0 取导数。三种径向-闭合对全部保留，不筛选。静态能量归一化中，radial energy 的一阶正规 quartic 修正为零，closure energy 修正为 A −.00747851、B −.00298507，已用真正被动 Gibbs covariance 校正，结果并非人为固定尺度归一。

| cutoff R | 未归一 signed susceptibility | 固定 Gaussian energy 归一 | 含被动 equilibrium energy 导数 |
|---:|---:|---:|---:|
|3|−.25920|−.25528|−.25452|
|4|−.38851|−.38227|−.38152|
|5|−.53568|−.52746|−.52671|

这是第一次清楚分离了相互作用而非几何的**形式物理机制**：A 两次 active 插入的中性复合方向量相对于 B 单次 active 的平方，被正规 quartic 顶点进一步压低。分解固定 energy 归一的 A susceptibility：
| R | outer Q, inner V | outer V, inner Q | two V on r_Q |
|---:|---:|---:|---:|
|3|−.18443|−.15473|+.03770|
|4|−.30850|−.18988|+.05769|
|5|−.45936|−.21515|+.08018|
B 的 outer Q 部分仅 −.02306/−.02645/−.02826，outer V 部分 −.000035/−.00276/−.00517。最大相互作用差来自 outer Q, inner V，即被动非高斯 Gibbs 权重对已插入的中性主动复合响应的修正，而不只是两次普通速率变化。

普通 linear Fourier 两点 correlation 在同一正规 quartic counterterm 下**一阶 u 导数为零，对任意有限 t 均成立**：Q 把 Wick degree1 映射到 degree3，OU 传播不混合 Wick chaos，和外侧 degree1 正交；真实被动 Gibbs 一阶修正由 degree4 势与 degree≤2 的两点基准积正交。故这里的 static signed susceptibility 在第一顶点已经不同于普通线性弛豫的变动。这提供 Nature Physics 故事的候选机制，但不是实际强相互作用的临界指数测定。

## 3. 重要反审计：可能是混合顶点 UV 壳，不等于普适指数
参考率在三尺度共用，旧模式的 diagram 不变。Gaussian covariance trace ΣC_k =3.28385、4.46316、5.86940，固定 energy ratio susceptibility 的逐壳增量 −.12699 与 −.14519，除新增 ΣC 得 −.10768、−.10325。其近似线性 UV 壳增长符合**mixed active-quartic operator renormalization** 的候选（梯度主动顶点可能补偿高波数 propagator 的衰减）。这只是三个 cutoff 数据，不能宣称渐近已证或普适 theta。正规 quartic tadpole 已减除，但 mixed operator 插入不自动减除。必须区分固定物理 UV 下的匹配系数与真实 IR 临界幂；要进一步从实际全非高斯理论中剥离可局域的 high-shell 项。
更不能进行截断外推：R5 的 A 第一 pair 相对一阶 u 修正达 −1.231，而实际 u_eff=5/3，形式一次项已经可能越过零，直接相乘是错的。需要实际 u 的非微扰响应。

## 4. 下一步可执行非微扰导数（不依赖弱 u）
取每一个实际固定 u 的真正 passive generator L_p(u) 与 Gibbs μ_u；以 Q=∂_u L_p、V 为同一固定主动算符。在固定 r 的零 H 偶参考或已明确联合源路径下，ψ0(u) 解 L_p ψ0=h_p=f L_p c−c L_p f，r_V(u)=h_V−Vψ0。A 的 r_V 为奇并在被动中心（H=0），ψ1 解 L_p ψ1=r_V。
真正固定被动相互作用强度下的**弱 g**系数
    K_B=E_μu r_V，K_A=−E_μu Vψ1；
且域条件满足时固定有限 g 的实际 skew 恒等式 J_B=g E_ρ r_V，J_A=−g² E_ρ Vψ1（A parity 参考）。在 u 非零处精确微分：
    L_p ∂uψ0=h_Q−Qψ0，
    L_p ∂uψ1=−V∂uψ0−Qψ1，
常数规范不影响 V。对 K_B: ∂uK_B=−Cov_μ(r_V,∂uU/D)−E_μ V∂uψ0；对 K_A: ∂uK_A=Cov_μ(Vψ1,∂uU/D)−E_μ V∂uψ1。若实际参考随 r(u)、H(u) 匹配变化，需把这些项进入 Q 与 U 导数，不能固定 Gaussian mass 假装完成实际匹配路径。
固定有限 g 的实际稳态导数若实际 L 的中心 Poisson resolvent 及积分可用，∂u E_ρ h=E_ρ ∂u h−E_ρ Q L^-1(h−E_ρ h)。完整版 movie 同理把 ∂u T(t)=∫ T Q T 插入真实全历史双 Poisson 恒等式，并最终结算
    ∂u I = ∫ (∂u p)log(p/q) − p (∂u q)/q，
    ∂u contrast=(∂u I_A)/I_A−2(∂u I_B)/I_B。
这个目标是实际 KL 而非我们的 static proxy。下一步应构造实际 interacting passive Poisson 的高壳可认证近似及实际中心残差控制，而非直接对上表做线性推断。

Gate D 尚未通过，确认集仍封存。

## 5. 固定帧距衔接：第二时间导数的独立算符核验
在真实平稳（此处形式 Gaussian 参考）有 d(t)=<f,T_t c>−<c,T_t f>，
    d''(0)=−2E[Γ(f,Lc)−Γ(c,Lf)]，
因为 E f L²c=−E Lf Lc−2E Γ(f,Lc)，第一同步项相消。径向 f 和 harmonic closure c 有 Γ(f,c)=2D_i k_i c，L0 特征率 α_i=2a_i、Ω=Σ k_i a_i，故 d'' 的 Gaussian 被动项也可以精确 Poisson 消除，沿同样两/三个 mixed 插入公式继续算。
独立有限 gap Wick 时间积分程序在 t=2e−6、4e−6 核对 u=0 的 d'' 基准，A/B 相对最大误差 .000205/.000266（有限差分截断随 t 缩小）。正规 quartic mixed d'' 的全部 R3–5 系数与 Ward 检验记录在 JSON。采用 d(t)/t≈J+t d''(0)/2 的**仅两项 Taylor 诊断**，原 t=.004 下 d_u log(||A||/||B||²) 为 −.24813、−.37285、−.51573（R3–5）。与静态 susceptibility 的方向一致，但没有封闭第三及以上时间导数；绝不是有限帧距混合顶点的精确系数或实际电影 KL。下一步如计算量允许用双/三 Duhamel 的 Wick 图直接积分，不以 Taylor substitute 验收。
