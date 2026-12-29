# 原 A 四时滞：真实带权 Witten Sylvester 消除全部二阶密度与二次传播插入

原 R3 真被动 μ、真实物理单参数驱动、固定 h=.004。沿用 Agent3（3fecffa… gap/curvature.md）数学平移零模 42g，删去已证明对反序差二阶系数无贡献的可逆二阶梯度漂移。令 A_g=A−gB，B=V·∇，ρ_g=dμ_g/dμ=1+g s+g²ν+…，W_g=W−gB₁ 为梯度交织一形式算子，W=A I+Hess U，B₁=V·∇+(DV)^T。T_g(t)=e^(−tW_g)，D e^(−tA_g)=T_g(t)D。F=X_a X_-b²、G=X_c，总电荷 ±c，取 f=D bar(F), z=D G；复化内积第一槽共轭。所有 * 在固定 μ 内积下。

此前共同张量给
    R(g)=μ_g Re(F C_g^scalar G−G C_g^scalar F)
        =2 Re ∫₀∞ μ_g[Γ(P_s^g F,P_s^g C_g^scalar G)−swap] ds,
    [g²]R(g)=实际 Peano 余项 R.
C_g^scalar=B_ω(A_g)，原多项式加四个指数值；一形式上 C_g=B_ω(W_g)。以下不采用 Gaussian 动力学。

## 1. 共同带权 Sylvester 及局部反对称源

在电荷 c 一形式上定义实际双线性算子/型
    Q_g=∫₀∞ T_g(s)^* M_{ρ_g} T_g(s) ds,
    W_g^* Q_g+Q_g W_g=M_{ρ_g}.
M_ρ 是密度比乘法。由梯度的双线性乘积和复共轭，两臂有
    R(g)=2 Re <f,(Q_g C_g−C_g^* Q_g)z>_μ.
这些积分先对光滑多项式和有限 s 定义；有限 R 小实 g 漂移一致强收缩、带电态中心化、真 μ_g 各阶矩和变分矩有界，保证尾项消失，亦可直接从 μ_g 内积建立型（μ 域写法不假定 ρ_g 是有界乘子）。系数层面，被动 W 在初始偶一形式电荷扇区的谱下界≥30；插入 B₁ 翻转场奇偶，奇一形式用奇标量电荷下界 9||q−k||₁+1 再加 9|k|²+1，得到≥29。带多项式源的一次/二次 Duhamel 在真域上积分。可先取紧支撑核、截断，再依矩与能量控制传到多项式。

设 K_g=Q_g W_g−W_g^* Q_g（反自伴），则
    W_g^* K_g+K_g W_g=S_g,
    S_g=M_{ρ_g} W_g−W_g^* M_{ρ_g}.
直接代入 Q 方程，所有中间项消失。这是局部不可逆源，不再需要求 Q_g。

真实概率流速度 v_g=g V−∇ log ρ_g，Ω=DV−DV^T。在 μ_g 内积中标量 −L_g 的反自伴部分为 −2 v_g·∇；一形式矩阵反对称部分为 gΩ。于是对任意同电荷一形式 y,z，
    <y,S_g z>_μ
      =μ[ρ_g v_g·(∇bar(y)·z−bar(y)·∇z)+gρ_g bar(y)·Ω z].
第一项用 δ_μ(ρ_g v_g)=0 做真实平稳分部积分，其中点乘内腿。令 P_sol 是固定 μ 中对 δ_μ=0 的正交 Hodge 投影；则
    ρ_g v_g=g(V−∇s)+g²(sV−∇ν)+…,
    [g]ρ_g v_g=P_sol V,
    [g²]ρ_g v_g=P_sol(sV).
因 s、ν 的真实 Poisson 式及有限矩，向量分解在 L² μ 意义成立。故 S_0=0，
    <y,S₁ z>=μ[P_sol V · area(y,z)+bar(y)·Ω z],
    <y,S₂ z>=μ[P_sol(sV) · area(y,z)+s bar(y)·Ω z].
**整个二阶密度 ν 已消除；S₂ 只需要真实一阶分数 s。** 这不是假定 ν 小，而是确切地在流中投影掉梯度。

## 2. Peano 滤波的有号实际公式

令 t_n=nh，c_n=w_n e^{ω t_n}/h²，C_g=W_g²−ω² I−Σ_{n=0}⁴c_n T_g(t_n)。常数项自动消失。由上面的 Sylvester 方程
    Q_g W_g²−(W_g^*)² Q_g=S_g,
    Q_g T_g(t)−T_g(t)^*Q_g=−∫₀ᵗ T_g(t−u)^*K_g T_g(u) du.
因此精确
    R(g)=2 Re <f,[S_g+Σ_{n=1}⁴c_n ∫₀^{t_n}T_g(t_n−u)^*K_g T_g(u)du]z>.
须保留 S_g 与所有指数项的有号消去，不可将四个时滞各自放大 h^−2。常数及 n=0 无贡献。

W=W_0，T=T_0，K_0=0。记 K_j=[g^j]K_g，则实际系数只需
    W K₁+K₁ W=S₁,
    W K₂+K₂ W=S₂+B₁^*K₁+K₁ B₁.
T_1(t)=∫₀ᵗ T(t−u)B₁ T(u)du。
从上式取二阶得
    R/2=Re{<f,S₂ z>
      +Σ c_n ∫₀^{t_n} [
         <T(t_n−u)f,K₂ T(u)z>
        +<T_1(t_n−u)f,K₁ T(u)z>
        +<T(t_n−u)f,K₁ T_1(u)z>]du}.
**原本 N₂ 的二次传播插入完全不需要**，只需真实一次插入和带电 Sylvester 源。K₁,K₂ 是同一带电 W 上的弱反对称型，而不是中性全空间 Poisson 逆。可用 K_j=∫ T(s) source_j T(s)ds 和带电半群收缩/后验残量。不能将 B₁ 移至外侧而不保留其真伴随。

## 3. 已知 score trial 直接作为局部源误差

令 s_T 为已归档的真实 shifted score 多项式试探，e=s−s_T，||e||₂<2.256。将 S₂ 中 s 替换为 s_T 得真实源试探 S₂,T。Hodge 投影是自伴收缩，于是对测试 area a=∇bar(y)·z−bar(y)·∇z，
    <y,(S₂−S₂,T)z>=μ[e (V·P_sol a+bar(y)·Ω z)].
故误差 ≤2.256 ||V·P_sol a+bar(y)·Ω z||₂（或利用更尖锐的已知 e 的 L4/L6 误差）。这里必须保留有号 area 与 curl 之和，不按全场 ν 的上千范数收费。μ 下对 area 的 Hodge 投影仍需真实验证；直接使用 Gaussian 投影只能当试探。此公式可以对多个时滞传播后的 area 作联合有号组合再定价。

当前这是一条**实际原模型的新严格降阶恒等式，不是实际有限时距排零证书**。仍须定价实际 K₁、K₂ 的联合回代与一次传播源，在原曲率门槛 −.9749 上成功。原 N0/N1/N2 comparator 条件虽通过，但实际误差仍未验证；不能因本降阶即宣称 A 或 Gate D PASS。无物理积分、无确认集、无 Phase04。
