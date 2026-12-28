# 原物理 A 的二阶弱静态方向响应：真 Hodge 双投影消去 H2

本页直接针对原冻结 A 观测和校准连续物理 drift b_ε=−∇U+ε B（B=β+H e0，H、g 同倍率），不同于另一个非局域 solenoidal + energy readout 控制族。不变化原相机，不增加数据。结论为严格结构桥，真实弱二阶系数数值尚未封闭。

## 1. 观测电流用被动真无散投影

给定原 A 的任意两个可观测多项式 f,h（如 neutral four-field 2|2 partition），W=f∇h。令 P_grad 为真实被动 μ 的加权梯度正交投影，W_s=(I−P_grad)W，因此 δμ W_s=0。对于每个实际 stationary ρ_ε=h_ε μ，time-reversal current v_ε=ε B−∇log h_ε；由于真实实际 v_ε 无散，差 W−W_s 是梯度，配对在 ρ_ε 下也为零：
  K_ε(f,h)=E_{ρ_ε}[v_ε·W]=E_{ρ_ε}[v_ε·W_s].
再用被动 δμ W_s=0：
  E_{ρ_ε}[∇log h_ε·W_s]=E_μ[∇h_ε·W_s]=0。
所以得到 exact all ε 瞬时有号公式
  **K_ε=ε E_{ρ_ε}[B·W_s]**。
真实 stationary score 的所有阶不必直接读取；剩下的是实际单标量 stationary expectation。适用条件包括投影 domain 和加权边界积分；对无界多项式可通过截断/矩条件处理。

## 2. 真实一阶势能 χ 决定 A 二阶静态强度

令 B=V+∇χ 为真被动 Hodge（δμV=0，Eχ=0），h_ε=1+εχ+O(ε²)。A 平移反号固定原观察，纯 V 路径全历史不可见；故 Eμ B·W_s=0（A 偶型 W）。
由 exact all-ε 公式，原 A 的 half-skew 二阶 ε 系数为
  K_A^[2]=Eμ[χ B·W_s]=Eμ[χ V·W_s]，
第二个等号因 χ∇χ=∇χ²/2 且 W_s 真被动无散。**不需要 H2 或 ∇H2。** 此为真实相互作用模型的静态势能—概率流混合 pairing，原物理 ε 线的一次驱动因子来自 V，另一次来自改变 stationary law 的可逆 χ。用于跨 τ 的信息指数仍须实际 semigroup、A 方向响应与 RG 本征振幅匹配。

同理两参数 j,p 族 L=L0+jV+p∇χ 的 instantaneous jp 也是上述 pairing。纯 j 轴严格零、纯 p 轴可逆。实际物理 J_RG 本征方向可能带势能投影，故上述 Jp 坐标不能替代 RG 混合场；必须明确匹配而非直接从 ε² 宣布 θ=2(ωJ+ωp)。

## 3. 有界参考与双 Poisson 进一步收紧

选已证 full χ_G 或可核验真实 Poisson trial χhat，β−∇χhat=δμ D+Y。则 eχ=χ−χhat=A0^−1 δμ Y，∇误差由 Y 投影 norm 控制。W_s 同理用 Gaussian drift-free W0=δν B，Z=(δν−δμ)B，W_s=W0−P_grad Z。原二阶系数可以重排为
  Eμ[χhat β·W0] + Eμ[eχ β·W0] − Eμ[χ β·P_grad Z].
不要分别爆炸估计 eχ、χ、β 大场：H+主动零均值已抵消；第二项 =〈∇A0^-1[(β·W0)_centered],Y〉，第三项用 δμ(χβ) 的 Poisson 试场消去梯度项或保留带符号 inverse pairing。利用 χhat 奇、W0 对应原 A 的偶路径统计，期望中真正允许项有明确 parity；所有控制只从已有 mathematical moments/算子生成。

进一步对于 G=B·W_s（奇），实际 stationary identity Eε G=ε Eε B·∇A0^-1 G（EμG=0）。于是原 A
  K_ε=ε² E_{ρ_ε}[B·∇A0^-1 G].
若能对这个**偶标量**的真实主动总体均值建立严格符号/有限驱动误差，即可跨过 instantaneous finite drive 的一个障碍，且仍不要求 H2/H3。对应 B 奇见证的 G 偶，需要二次 Poisson 消除奇中间项，已在有限驱动 anchor 报告推导。两个静态结论均尚未替代非零 lag 与完整 KL。

## 4. 与 Jp/J² 机制辨识的关系

用同样的 bounded characteristic tests（source Gaussian 上已实现 Jp 与三种竞争方向分离）在原实际 interacting generator 中计算混合 score，比另造相机或拟合三个静态 p proxy 点更直接。此式提供 **instantaneous polynomial 正确起点**，但不能将 controlled energy-readout 的 signed coefficient 搬到原实动力学。下一步优先支付 h=.004 的 actual semigroup signed remainder；随后考虑原 A 的二阶 physical coefficient 与 true RG matching。
