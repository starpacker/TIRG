# TIRG 2026 年末交接入口

**首先看原 Gate D 的二元问题：在原 F=0 三维 M1 固定物理驱动下，深负质量是否存在真正移动临界点？目前尚未证明存在或排除。Gate D = INCONCLUSIVE / NOT PASSED。** 已证小负质量窗的保证端点明确但不能外推到深候选。原冻结指标未改，不开启确认集，不把备选非临界定理冒充真临界主结论。

## 1. 阅读顺序

[年末最终研究交接候选](FINAL_HANDOFF_ZH.md) 汇总所有原 Gate 的真实裁决、已证物理结果、剩余缺口以及可复现的备选研究稿。

1. [Gate D 冻结裁决](GATE_D_DECISION_1845_ZH.md)，[E/F/Q/G 全闸门账本](EFQG_GATE_LEDGER_ZH.md)。
2. [最新非临界显式窗口和旧方法障碍](ROUND_142_WINDOW_AND_PROBE_LIMIT/REPORT_ZH.md)，[同盒阈值的真 EPR 上下界](ROUND_143_EXPLICIT_EPR_VOLUME/REPORT_ZH.md)。
3. [精简科学主稿（推荐阅读）](G_MANUSCRIPT/CONCISE_MAIN_EN.md)，[完整备选英文稿](G_MANUSCRIPT/MANUSCRIPT_DRAFT_EN.md)，[精简证明补充](G_MANUSCRIPT/SUPPLEMENT_PROOF_MAP.md)，[可复现四联图](G_MANUSCRIPT/figures/overview.svg)，[真正最近文献对照](G_NOVELTY_AUDIT_ZH.md)。
4. [全新目录复算日志](G_CLEAN_REPLAY/README.md)。本文件下的一键检查整合89份左右独立数学检查（80个 collaboration test entries，最新显式窗另查2项，main 关键 E/F 复算），并核验119个精确源 SHA。避免将不同级别的测试数量简单相加当成独立物理证据。

## 2. 源代码和复现

当前主线：`research/critical-field-calibration-20261227`。独立协作分支：`research/tirg-final-analytic-assist-20261231`。后者未合并到当前主线；保留其 immutable commits 供独立复核。
推荐先在本地 clone 用户原 repo，然后获取两条 research branch。以下命令只获取 Git objects 和执行原确定性算术脚本，**不是模拟、不会请求物理采样或写 repo**。Python 3.10+、NumPy/SciPy 为必要依赖。若已 clone，省略 clone。

```bash
git clone https://github.com/starpacker/TIRG.git
cd TIRG
git fetch origin research/critical-field-calibration-20261227 research/tirg-final-analytic-assist-20261231
git switch --detach origin/research/critical-field-calibration-20261227
python final_20261231/verify_release.py --output /tmp/tirg_2026_replay
```

verify_release.py **不从 mutable branch 读输入**；它从固定 main source `00fc3923e2b03556e42c882790c00d6dfefaee78`、collaboration source `7e25e493287d20f15c5227a8a7d91768010af3e1` 和 latest explicit window source `bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce` 取 exact file bytes，按 119 条证据 SHA 和两条新 verifier SHA 检查，并在系统临时目录执行。需要这三个历史 commit 在本地 Git 能访问。缺失即停止并指出对象/路径，不回退到新的文件。原历史 raw binary 数据的全部再生产不在命令范围。

本轮该脚本在 exact-source 新目录模式独立验证：
- 119/119 source hashes；
- 80/80 协作 entries、20/20 upstream receipts；
- latest 1/800 window 与 separated-probe limit arithmetic；
- R127、R122 exact byte match；
- E static、finite lag 与 F curvature JSON byte-identical；
- F M3 true-cycle independent reference match。
这些通过的是 **数学/已归档证书 replay**，不是 Gate D PASS。另有 [22:24 后期证据回放](G_CLEAN_REPLAY/RECENT_REPLAY.md) 独立复算 R161/162/164/165 的 4 个 exact Git blobs，全部哈希吻合，10、8、12、42 个纯算术守门均通过；不是新增理化试验，也不把检查数量视为物理证据数量。

## 3. 真正可交接的科研贡献

- 原 M1：[R149 局部粗粒化长度定理](ROUND_149_LOCALIZED_MESOSCOPIC_CAMERA/REPORT.md)：非临界真实场的局部平滑平均半径增大时，真带噪 KL 的正幂衰减不依赖固定全局 Fourier 观测。[R148 多维鞅定理](ROUND_148_POLYNOMIAL_IR_CAMERA_BUDGET/REPORT.md)：在显式非临界窗内，固定物理时钟且相机模式数可按一小正幂增长，真实 noisy KL 仍趋零（加强 R147 对数预算）；显式真非临界区间、真 EPR 的双侧体积广延性、实际 noisy long-wave movie 的正幂体积上界；正确 physical clock 与 engineering-clock stretch 区分。真实深固定负质量 still open。
- 原 R3：同一连续主动稳态下严格 IA<IB、20% finite sample 和 high-confidence optimal detection 次序。与 deep mass family 不混用。
- M2：[R165 一比特传感器手性校准](ROUND_165_M2_HANDEDNESS_CALIBRATION/REPORT.md)：相同真非高斯完整单帧律、各单通道全部历史、硬件与噪声，只有每部电影一次手性校准标签不同；η=0 严格全史 blind，固定短窗 I=Θ(η²λ²)，同一次未知手性的长电影误判下限 (1−η)/2 且可达。该模型类可用第一通道时偶协方差推断 EPR，仍非临界指数。 [R155 局部粗粒化及完整等时协方差匹配](ROUND_155_LOCALIZED_ROTATIONAL_GAUSSIAN_ARROW/REPORT.md)：与 M1 一样的局部平均尺度上，真实相互作用旋转场也高斯化，但选中的时间箭头仍存在；[R145 真正相互作用 IR 高斯化](ROUND_145_ROTATIONAL_IR_GAUSSIAN_ARROW/REPORT.md)：高斯化本身并不导致箭头消失；真实 covariance 的时反结构决定可辨识性。[R144 体积一致性定理](ROUND_144_M2_VOLUME_UNIFORM_SELECTION/REPORT.md)：固定物理时滞、相同低波数空间分辨率及 SNR 的两相机在任意体积仍分别严格零与统一正 KL，真实相互作用晶格 EPR=Θ(N)。此前全史 reflection no-go、任意线性相机精确 Gibbs Fisher selection、等资源观测最优保证、固定时滞 weak-sensor 恢复和可达到检测样本量；真非 Gaussian coupled two-site deterministic numerical cross-check。
- M3：原冻结 adaptive vision cone 的正确 inverse scan、实际两站局部观测严格正协议 KL、全 sweep extensive 下界。未执行真正 critical independent replication。
- 受约束 EPR：[R146 样本成本](ROUND_146_REVERSIBLE_CAMERA_DENSITY_COST/REPORT.md)：固定阶数 p 的纯 time-even 曲率法以 O(ε^(-2-4/p)) 独立电影估计隐藏耗散密度，常数与体积无关。若准确固定原物理模型类，完全反演可逆的 even 记录仍可由 time-even covariance 精确辨识耗散；明确 curvature-only 和 full path compatibility 不同。

严格区分 [查新与已有工作](G_NOVELTY_AUDIT_ZH.md)。备选论文未投稿，用户/合作者 authorship 未自行决定。原 Nature-level critical headline 未达到，不能保证期刊。

## 4. 深负质量最新解析缩减

[R150](ROUND_150_DEEP_MASS_UV_MEMORY_TRUNCATION/REPORT.md) 真实原模型对全部 β≤.234：固定同一低频历史及高频噪声时，|k|≥1/4 的高频初态差在物理时间中至少以 0.0855 速率收缩，且对低频漂移的远史高频初态误差有体积一致指数上界。[R151](ROUND_151_DEEP_MASS_UV_TANGENT_MEMORY/REPORT.md) 进一步严格消元真实高频切向动力学，固定低频输入/输出的平均记忆核在物理频率半平面解析、时间矩一致有界；低频切向与随机记忆核的相关性仍未支付。[R152](ROUND_152_ADAPTIVE_TANGENT_HIGH_RESOLVENT/REPORT.md) 把高频消元提升到真实全场依赖的 lifted tangent 算子：深负质量下真正高频 resolvent 统一解析，低频 Schur 有界在明确的二次加权范数中；未证明这些低频范数或反馈符号足以关闭临界性。[R153](ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) 进一步用精确平方完成消除高块反馈的最坏负向影响，得到低 Schur 实部的有界饱和势下界和明确充分验收式；该真实低态加权下界仍未证明。[R154](ROUND_154_DEEP_HIGH_INNOVATION_GIVEN_LOW_HISTORY/REPORT.md) 证明即便已知完整初态及连续低频历史、仅 0.1 物理时间后，真实高频仍有 >0.322 的条件均方涨落，点位条件方差倒数的空间历史平均 <3.1；但自适应低频权重仍可能集中在低涨落区域。[R156](ROUND_156_DEL0CALIZED_ADAPTIVE_LOW_FORM/REPORT.md) 已证明任意状态依赖、空间不局域低 profile 的正下界，并用旧静态原始矩得到 12/12 名义非自适应恢复余量；该下界未达到深质量 β，旧数据也不认证总体。D 仍未通过。[R157](ROUND_157_FAST_UV_SCHUR_CANCELLATION_COUNTERMODEL/REPORT.md) 给出严格区分理由：独立构造的移位四次慢模+快 Gaussian 高模同时具有高频初值遗忘、条件创新、正的直接低恢复和解析记忆核，但核积分恰消去低二次项，χ 仍发散。此逻辑反例不是原模型反例。[R158](ROUND_158_ORIGINAL_ADAPTIVE_SCALAR_GUARD/REPORT.md) 重算此前已授权的原 R4/R5 静态开发档：q,z 四阶全局自适应标量 profile 的 72/72 训练最小下界及互补链冻结评估名义上高于裸质量；最小训练余量仅 0.0000623，非真实平稳总体、体积极限或确认集验收。[R159](ROUND_159_TRUE_DETERMINISTIC_HARMONIC_SCHUR/REPORT.md) 独立复算新协作 9 个源码 blob、6 个有理证书全部通过；保留低高正交性得真实总体调和下界，625/625 质量区间至 β=.15625 的确定性低 Schur 实部严格正。此处随场高响应允许适应，但低输入仍为确定性。[R160](ROUND_160_TRUE_DEEP_DETERMINISTIC_SCHUR/REPORT.md) 用真实原场 J/J^T 输入输出不对称和高 resolvent，进一步证明全部 β≤.234、任意确定性低 Fourier 行的真实 Schur 实部统一 >.018，含两深负质量；完整低块随场自适应反馈仍未过。[R161](ROUND_161_ADAPTIVE_IR_ENERGY_NECESSITY/REPORT.md) 联合真实均值切向和空间动能的积分预算，证明若深候选 χ 真发散，在同一 .85 低频块中随场变化的零均值响应至少承担 4.036%（β=.15625）或 2.082%（β=.234）的全部梯度积分能量；高块适应不能单独驱动发散，低块必要条件尚非排除定理。[R162](ROUND_162_COLLECTIVE_STATIONARY_CANCELLATION_AUDIT/REPORT.md) 复核协作 06673cf 的单低复平面波任意随场振幅加真实高响应一致衰减（8/8 独立有理核验），及逐实 Fourier 坐标删去后真实快照力涨落的双向判据；实际同时多低模联合反馈仍未过。另有严格的平移不变、对角协方差、单坐标条件热宽但集体发散的逻辑例子（不是 M1），防止把逐模结果误判临界排除。[R163](ROUND_163_RANK_ONE_POSTERIOR_THERMAL_BALANCE/REPORT.md) 在真实秩一噪声擦除的条件后验动力学中，保留局域协方差鞅和交叉噪声，利用原割线四次耗散证明若 χ 发散，这些秩一噪声修正相对隐藏涨落全部趋零，而真实可见条件场的局部热浴仍须提供完整 8π/3；真实均值与隐藏方差的联合漂移须承担该有号代价（式 9）。尚无足够的联合漂移下界，非 PASS。[R164](ROUND_164_POSTERIOR_JOINT_FIELD_GRADIENT_THERMAL_MATRIX/REPORT.md) 保留真实割线中的主动平方，控制同一后验隐涨落加权下 m 与 ∇m 的二矩；任意同一 4×4 PSD 观测组合的联合漂移都需支付热矩阵 (8π/3)diag(1,1/5,1/5,1/5)，且秩一丢失与交叉噪声主阶为零。该矩阵条件仍非原深临界判决。

## 5. 若未来研究者想重新开启原 D（不属于本轮继续工作）

先决定能否从第一性原理证明或排除原固定 drive 下**移动临界点**，不要重跑旧有限盒小波形或同类局部常数优化。最新 separated thermal test obstruction 说明其单独上界即使自由选择 probe也达不到两深候选。只有满足原真临界确认后，才允许测同一族独立物理 z、θ_A,θ_B、奇异 EPR、J²/Jp 竞争。独立补偿场路径可依据原 prereg 另行授权开展，永远不拼接 F=0 档案。未来任何新物理积分/盲集读取都不由这份交接自动授权。