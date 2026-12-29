# TIRG 科研悬赏板 · Gate D（2026-12-29）

这是可以并行认领的独立数学/物理子任务，不涉及奖金。每项有明确输入、最小验收、可复算交付。当前 Gate D **OPEN / INCONCLUSIVE**，不得把局部定理、Gaussian comparator、单盒 IA<IB 当作临界验收。

## 固定研究边界

- 原三维 M1、零外场、连续主动稳态、固定物理驱动、原 A/B 相机，5 帧 h=.004。不得混用离散 MH 启动或独立共轭场质量校准；不得改相机、驱动、验收阈值或帧距。
- 原 R3 新开发积分 512 已耗尽；此悬赏默认 **纯数学/已有归档复算**，不购买新轨迹、不打开 confirmation，不作 Phase04。如确需新增实验，只提交预注册、预计价值和预算，等负责人另行授权。
- 总目标不变：独立校准相关长度 ξ 和物理时间归一化，证明 H_A/(p_B² H_B)=ξ^{o(1)}, I_C=H_C ξ^{o(1)}, p_B=ξ^{−(Δ_E−Δ_σ)+o(1)}，并证明 J_B、物理检测代价与两个非零不同信息指数；候选机制 θ_A−θ_B=2(Δ_E−Δ_σ)。不能把 R 当作 ξ、工程 .004 当成已匹配临界时钟。p_B、J_B 是原 noisy movie posterior 对象，不是 hidden sign saturation。
- 允许设计解析试探，例如 cutoff 分块、Poisson trial、滤波器；实际误差必须付清并与同一协议、同一试探中心匹配。Gaussian 仅数学参照，合成例子仅恒等式检验。

## OPEN 悬赏（可直接派给不同 agent）

| ID | 优先 | 题目 | 当前欠缺 |
|---|---|---|---|
| [D-B01](B01_SHARP_BOUNDARY_GAIN.md) | P0 | 薄高壳非局域 sharp-UV gain | 真实局部 nonlinear optimizer 已付，实际 projector defect 未证 |
| [D-B02](B02_MEAN_DIRECTION.md) | P0 | 真主动条件均值方向的各向异性协方差与增益 | 中心矩全阶已证，mean-direction 工程上界仍多 R 幂 |
| [D-B03](B03_NOISY_MOVIE_CUT.md) | P0 | 低历史 → 原 noisy common-movie cut 的隐藏协方差 | stronger history 的预测不能代替原 posterior |
| [D-B04](B04_EVEN_HIGH_FEEDBACK.md) | P0 | 高频差频、完整内域 inverse 与 J² 竞争机制 | 反例证明不能逐场丢掉；需实际 weighted 条件均值或真实物理反证 |
| [D-B05](B05_CRITICAL_KL_TAIL.md) | P1 | 原固定驱动完整 KL/H 的未裁剪方向尾 | 真实稀有权与部分回返已付；剩高幅/score 修正 |
| [D-B06](B06_INDEPENDENT_STATIC.md) | P0 | ξ 与原 B 后验 p_B、J_B 的独立非零尺度 | 不能从 H_A/H_B 反定义 p_B，不能有限 R 拟合宣布极限 |
| [D-B07](B07_CLOCK_DETECTION.md) | P1 | 物理时钟匹配与真实连续检测代价 | 单块 H 与原 5 帧不自动给连续长记录指数 |
| [D-B08](B08_REPEATED_RATE_ORACLE.md) | P0 短任务 | 独立有限时卷积 oracle | 辅助 Agent3 的 matched center，保留重复谱率安全性 |
| [D-B09](B09_MH_JOINT_DEFECT.md) | P1 短任务 | 一个实际 MH accept/reject step | 辅助 posterior 线程联合有号误差，避免重复 sweep |
| [D-B10](B10_SHELL_SCOPE_AUDIT.md) | P1 依赖 | 薄外壳 δ0 与原质量窗口 | 显式适用域审计，不能推广 broad high |

## 已有负责人，不重复开悬赏

- **Agent 3：原 R3 五帧有限时距签名中心。** 已有严格同阶重求和传播余项 <1.39e−9（6306f2e），曲率 (−2.837,−1.999)，但对应有限中心 S 未包围。继续同一行账本，不重算无关时钟。如果需要额外计算，可协商分担 S 的有限多项式静态消元，须与 Agent 3 确认同一截断行。
- **后验控制线程：原 R3 actual-posterior A、B KL 双端。** 已有 frozen conditional IA<IB，但下一目标是 joint true MH accept/reject defect，不是再做 control basis sweep。与本板跨尺度数学任务分开。
- 主线负责把通过的子证书接回总 Gate D；单项 PASS 不能改总 Gate。

## 认领与提交

1. 从本板 immutable commit 开始，每项建独立分支，例如 research/tirg-bounty-D-B01-worker；只新增自己目录（reports/TIRG_BOUNTY_D-B01_worker/），不覆盖其他 agent 文件或改祖先。
2. 复制 CLAIMS.md 模板至自己结果目录，写 ID、基准 commit、计划、预计时间和是否需要主线确认。用 Git commit 记录，push 后把 hash 回交主 agent。不得 force push、提交凭据或并发覆盖他人结果。
3. 建议第一轮 45–90 分钟。先读既有证明、跑最小复算；若发现路线无法支付真实误差，提交准确负结果、反例或精确缺失不等式即可，停止重复浮点大图/同盒 sweep。
4. 输出 REPORT_ZH.md（结果、假设、推导、独立检验、局限），verify.py/check.sh（纯数学复算，必要时精确有理/向外舍入），实际日志、输入 provenance 和 SHA256。区分 **VERIFIED / PARTIAL / COUNTEREXAMPLE / BLOCKED**；若仅 comparator/代数/合成，明确标注。
5. 新 physical 数据或预算先提交预注册并得到明确授权。不因结果不理想调低 Gate。所有 negative results 保留。

## 我建议先派发

D-B01、D-B02、D-B03 可完全并行。D-B04 是跨尺度核心物理竞争，尽早让另一位理论 agent 专攻。D-B06/D-B07 独立审计，不要等所有局部证明完成才发现 ξ 或 clock 不匹配。D-B05 依托已付的真 entropy/体积控制，不重复绝对高矩。D-B08 和 D-B09 是较快的独立协作小任务；D-B10 是核定适用域依赖。
