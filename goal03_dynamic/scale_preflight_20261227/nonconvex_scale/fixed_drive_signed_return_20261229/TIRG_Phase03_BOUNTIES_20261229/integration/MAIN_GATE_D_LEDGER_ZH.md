# 主线整合：这些悬赏分别补哪条 Gate D 条件（2026-12-29 12:16 UTC）

总状态：**OPEN / INCONCLUSIVE**。以下是可引用的实际证明和精确缺口，不是累计局部 PASS 就等于 Gate D。原零场 M1 固定物理驱动、原 A/B 五帧 .004；真实临界标度 ξ 必须独立于 R。原 R3 512 开发积分耗尽，确认集封存，Phase04 未授权。

## 最终接受判据（证明链，不是新门槛）

| 检验对象 | 当前真实证明 | 仍缺什么 |
|---|---|---|
| 原 fixed-gap A, B 在实际有限盒非退化 | B R3 已证；A 真曲率 (−2.837,−1.999)；同阶重求和 .004 严格传播尾<1.39e−9（Agent3 6306f2e） | A 对应有限 signed 静态中心。Agent3 主项，D-B08 仅独立 scalar oracle |
| 原 actual H_A/(p_B² H_B)=ξ^{o(1)}：上/下均要 | true mixed visible polynomial 和 short hidden sign mismatch 部分已付；实际 pJ direct return；true safe thin-shell中心 moments、quartic retained dissipation、物理中心 gain/mean conservative bounds | D-B01 sharp gain；D-B02 mean engineering direction；D-B03 actual noisy cut; D-B04 even competing source；以及真实 signed lower witness |
| 原 H_B 的物理独立尺度 | B R3 actual fixed-gap lower；静态 p_B>0 到有限盒。原四臂后验 exact comparison 见同提交的 tirg_actual_fixed_arm_posterior_comparison | D-B06 ξ,p_B,J_B 独立有限幂，证明四臂 w_B 的实际上界及 p_B/J_B；非由 H_A/H_B 反定义 |
| I_C=H_C ξ^{o(1)} | actual Gaussian movie KL tail equivalence (Agent3)，真实 clipped active conditional mean no volume blowup；真实 rare weighting 路径熵、R^-2 fast kernel、projected cubic | D-B05 完整未裁剪 reached source/真实 orbit closure tails |
| 物理 z、两个非零不同指数与检测代价 | exact independent-restart H^-1；true continuous-block directional negative norm criterion / history affinity product | D-B07 actual clock and continuous uniform estimates；严格同一 physical budget；不能把 R 当 ξ |

## 真实 fixed-arm 与原 mixed posterior 的最短连接

在等权真实物理符号 σ 和播放方向 ε mixture（实际 camera），令 d=E[σ|Y], w=E[ε|Y], j=E[σε|Y]。若项目 frozen p_B,J_B 分别是 ||d_B||,||j_B||，则由实际概率表：
    H̄_C=E[(w²+j²−2d wj)/(1−d²)] （零分支质量按原定义）,
    S²=||w||²+||j||², P=||d||,
    S²/2≤H̄_C≤S²+PS, |H̄_C−S²|≤PS.
原零场反号对称令 H_+=H_−，因此 J_B 的真实 lower 可直接给 fixed-arm H_B lower。如果 D-B06 独立证明 ||w_B||≤J_B ξ^{o(1)}、p_B≤J_B ξ^{o(1)}，则 B 的 fixed physical H_B=J_B² ξ^{o(1)}，不必另外要求 sign posterior denominator 的 uniform lower（饱和稀有电影也包含）。如果 P_B≫J_B，则这条不够，需要 sharper actual mixed test/尾；不能假设 p_B/J_B。
对于 A，真实 normalized test O 的响应 |E[ε O]|≥c p_B J_B ξ^{-o(1)} 可给 direction posterior lower（在同一 mixture），并由 fixed-arm comparison 支撑 H_A lower。上界则必须控制全部 relevant actual tests/投影及 rare conditional likelihood，不可单个正 witness 替代。

## 结果如何回主线

返回任意 card commit 后，先把它对应到此表**一个精确不等式**。确认合法归一化、actual law、量纲、权重、有限幂前提、是否可与其他证书同用。只有全部必要条件真正支付，才允许更新 Gate D。任何负结果、反例、"只能 under assumption" 均保留；若候选 Δ_E−Δ_σ 机制不成立，报告真实物理反例而非更换原目标。
