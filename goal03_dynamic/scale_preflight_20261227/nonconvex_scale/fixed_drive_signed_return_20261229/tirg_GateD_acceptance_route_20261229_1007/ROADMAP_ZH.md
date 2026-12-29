# Gate D 冲刺：实际可验收路线，而非继续堆叠单盒符号证书（2026-12-29）

**核心目标不能改：** 原 M1 同一三维相互作用临界族、固定物理驱动、原始相机 A/B 五帧 h=.004，通过独立物理尺度 ξ、动力学尺度 τξ 与完整 KL/检测代价，证明两个非零独立信息指数。具体候选机制要求
    H_A/(p_B² H_B) = ξ^{o(1)},  I_C = H_C ξ^{o(1)},
    p_B = ξ^{-(Δ_E−Δ_σ)+o(1)}
从而 θ_A−θ_B=2(Δ_E−Δ_σ)，并确认时间箭头检测相对普通临界弛豫的额外标度。不能把 R 当 ξ；工程固定帧距 .004 与物理时间归一必须严格一致。这里 p_B 为原驱动符号/放映四臂后验，不是新造 p，也不由 I_A/I_B 定义。

## 已封存的关键控制（不再重复购买）
- 原零场实际 R3 固定 g=.02 旧完整条件 KL 单盒排序严格 IA<IB；另一个协作者报告进一步给出 A [.00300222458,45.401278] μnat，B [53.18468921,141.191796] μnat（Agent3 引用联合报告，未另重估）。Ref [f7ad393](https://github.com/starpacker/TIRG/commit/f7ad393f3c338f33ab0fbf3b652765e6e5046c55)。
- 真正相互作用原 R3 固定 .004，完整弱 I_A=O(g⁴)、I_B=Θ(g²)；B 的实际正弱 KL 系数>6.68e−8 nat；原物理 g=.02 同一 B 三角腿已用独立直接证明严格排零。Refs [e54f798](https://github.com/starpacker/TIRG/commit/e54f798d70fd22d43ef21bd6a53b4628d2f30226)、[f51bf24](https://github.com/starpacker/TIRG/commit/f51bf24f62d3158aae6ca1334e43204dfdbd03fd)。
- 实际 R3 原 p_B 的 local product upper H_A/(p_B²H_B)≤C_R；静态两物理源 Gram 非退化，固定帧距 B 动态分母正。A 的隐藏通道 J²/Jλ 静态反号竞争，总物理静态行列式>0.0285，真实联合 skew 有限时价已付，但 true D 对称传播及 endpoint/T2 仍未付。Refs [90e79ed](https://github.com/starpacker/TIRG/commit/90e79ed96cdd5abd0c20b30900b2149e32ab51f4)、[05e1ccc](https://github.com/starpacker/TIRG/commit/05e1cccc7560a5e7b65d418759bbcaa5107195f9)、[57fd84c](https://github.com/starpacker/TIRG/commit/57fd84c358fa09cf5914eb27068d2de6c2f4f804)。
- Agent3 的实际 R3–R6 射线/响应秩证明给出除有限例外正帧距外的固定盒弱双侧指数、连续检测成本；冻结 .004 的 A 全矩阵仍待认证，R3 的 B 部分现已补上。不把有限盒的弱驱动阶换成 ξ 幂。

## 路线一：最优先的跨尺度机制决策，先判断是否有非局域竞争项

**A. 硬 cutoff 边界、实际高壳反应。**
现在已证明实际高指数二形式从 HH 到 LL 必须经过两次 mixed transfer；局部高逆谱隙不能支付低 Schur reaction。高壳各向同性 scalar leading 在 antisym 后抵消；锐截止的 scalar SD 外表面为 |k| nonlocal exterior vertex，平均热质量仅重整化分母。真条件 Gibbs 重求和后某些低电荷对的对角表面在实际尾/安全质量条件下仍严格有号；高连接六阶有正的同尺度子集。低 offdiag smooth bulk 衰减，零模边缘也精确抵消；其余外表面、conditional means、非对角高协方差、真正高 score 插入未支付。Refs [7a9ae7a](https://github.com/starpacker/TIRG/commit/7a9ae7a8bd669c697da911bcb90569b3fdaad323)、[ac1d9a5](https://github.com/starpacker/TIRG/commit/ac1d9a5f2c93da177714628cbfa08d0e00dd468d)。

下一条可执行判据：对连接/非对角所有主导行记录真实 routed momenta 和同时满足的 cutoff masks；若多个固定平移，必须使用并集表面系数 ∫max(0,j·ω,k·ω,...)dω，不能直接相加单条 loss。对于偶角权重，二平移并集/交集是单 cap j,k,j−k 的半和/半差；实际角权重需要独立 envelope/limit。直接 mixed Hodge scalar 项经检查是两个单 mask 的有号差，不可人为改为并集；连接项的 p,r lens 有 O(R) 位移，不是固定 cap。再把可比较的 actual conditional weights 和 score 梯度放入同一个 signed ledger。**决策 fork：**
1. 若 |k| 系数在全部真实项相消，证明剩余对原 reached low tests 是 ξ^{-δ} 或至多独立 p_R 的尺度； 
2. 若不相消，不拟合 counterterm，独立计算该物理算符在临界族的 scaling/overlap，是否被 p_B 真正吸收或较 Jp 更快衰减；
3. 若均不能，保留精确反例/不充分项，不能宣布 Gate D，且不要再做只验证 R3 同一局部腿的计算。
这是当前最能决定科学机制的分叉，而非简单增加积分。

## 路线二：把完整原电影的上/下端压缩为实际可验收对象

**B. 真实高条件 low history/filter 到相机。** 目标不是 global score norm：对原观测出发的固定 charge e,b,c，证明真实条件高 pair 方差 O(R^-1) 或相对物理标度足够小，支付 low feedback、非多项式 history、true active 条件与原 noisy cut 差。已知 conditional Gibbs gap 仅用于 passive 高壳，不能自动赋予 active path。

**C. Full H_A upper/lower via Agent3 的 15 块判据。** 由真实 Gaussian readout precision interpolation，
    H_A 与 H_ab + H_bc − H_b + T_{a,c|b} + N_{a,c|b}
双侧比较（至多对数平方），其中 T 是条件混合三阶矩平方积分，N 是真实反向对齐 feedback 正部积分。递归展开共有边缘与单腿时序恰得 15 个非负积分块：14 个落在 B 已共享单模/双模历史上，1 个 a,c|b 需要 A 完整三模。优先做14个共用块统一上界，再独立攻最后三模反馈；严格保留 N，不能只算 T/静态曲率。要求每块 ≤p_B² H_B ξ^{o(1)}；相应至少一个真实观测块或直接尾鲁棒 witness 提供 ≥p_B² H_B ξ^{-o(1)}。这是**验收对象**而不是 15 个标量/额外曝光，允许数学 precision interpolation，不改变原仪器。若 M 至多 ξ^O(1) 且目标有限幂非零，因子仅 ξ^{o(1)}。见 Agent3 bridge/spatial.md。

**D. 真实 p_B,H_B 独立尺度和固定驱动条件。** 以原物理模型/静态校准选定临界族（非由方向性结果调参），独立 ξ、J_B、p_B finite-power 下界/上界。当前已有实际单盒弱分母正及 B 固定源正；没有各 R 同一固定物理驱动的完整下界。不能将 R3/独立共轭场质量校准/离散启动/MH 混用。若要新增验证，必须先明确检验具体 critical quantity、冻结物理参数/种子/验收与预算，再问授权；512 原开发积分已经用完，确认集保留。

## 路线三：数学到论文核心检测成本的最后闭环

**E. H→KL 不再要求所有白化高矩。** Agent3 kl/tail.md 给严格 true 原相机公式
    |√I−√T_H(A_reverse(X))|≤C√(H log((1+M)/H)).
其中 A_reverse 是真实倒片无噪接近球代价，T_h 是最高 h 概率质量积分，不是均值。这提供独立尾门：以 h=p_B²H_B（A）或 h=H_B（B）证明 T_h(A)≤h ξ^{o(1)}，连同 H 的上界即可给 KL 同幂；H 下界已自动给 I 下界。可利用原稳态轨道时间反射+空间相位配准，真实 orbit distance D 的高分位 T_h(D²) 足以，孤立大帧/相同背景可消；但不能把总径向能量当作已付 normalized tail。用 joint 二时尾或 actual orbit 代价而非全场稀事件 brute force。

**F. 真检测代价与动力学归一。** 独立重启由 affinity H^{-1}，连续记录另用实际预测方向负范 B_n 和历史平均亲和度亏损，不用全场混合常数假定统一。独立 τξ/ξ 和物理场距处理才能转成 θ_A−θ_B=2(ΔE−Δσ)，检查时间箭头相对普通临界弛豫 extra detection exponent。

## 并行任务与资源决策
- 当前高壳合作线：实际 multi-mask incidence/σ-score sextic/low Schur signed cancellation；以 A 判据为首要短期决定项。
- 当前有限时距合作线：用 Agent3 四滞后实际秩判据、已有 R3 真 moment/energy 证书，优先 actual full A coefficient lower；固定盒一般 h 结论不能自动替代 .004。此线服务于 C 下端/竞争机制，若不突破停止重复投局部上包。现有两个实际静态 D 源列已严格满秩，时间传递尚缺。
- 主线：将 15 块与实际 high filter/conditional covariance source 逐项对应，优先共同边缘、最后第三模；同时核对 D/E 的物理独立匹配与尾门。
- 所有阶段独立 push immutable commit。负结果（锐截断项同阶潜在竞争、D3 边界流、高阶余量不足等）保留；不能通过调参或弱驱动外推把 FAIL 改 PASS。仅在以上所有 critical 固定驱动条件实际成立后进入 Phase04。

这份路线避开“成功也回答不了核心问题”的局部计算；每个环节都直接对应 Gate D 可量化必要/充分对象。当前 NO PASS，Nature 主刊目标取决于最终真实结论，不保证投稿结果。
