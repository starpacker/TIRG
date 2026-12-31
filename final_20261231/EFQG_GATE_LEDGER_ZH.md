# E/F/Q/G 独立工作终审与原冻结 Gate 账本（阶段性）

原始 TIRG_ROADMAP.md v1.0 和 pages/10.md 预注册不修改。18:43 的 Gate D 裁决为 NOT PASSED / INCONCLUSIVE。后续工作在同一证据约束内完成可独立完成的理论、算术和示例数值验证，未正式重开 D-gated Phase04/05/06。此页为当前正式状态与研究价值的清晰区分，供最终交接复查。

| 原 Gate | 决策 | 可复核证据与边界 |
|---|---|---|
| A | PASS（Phase00 原预注册范围） | pages/11.md、pages/10.md；真有限盒 weak A 禁止、B 允许，限定 u>0 存在某个小区间；非临界证明。 |
| B | PASS（原精确 benchmark） | pages/03.md，历史16项通过；本轮重新验证多个原 downstream receipts，但旧 Phase01 zip 未能重获并独立运行。 |
| C | PASS（近4D 一圈形式预测） | pages/08.md，θ_B=2−ε/6+O(ε²)，θ_A=4−ε/2+O(ε²)，不是 ε=1 三维确认，不称固定点实际已测。 |
| D | NOT PASSED / INCONCLUSIVE | [18:45裁决](GATE_D_DECISION_1845_ZH.md)；最新 [R142](ROUND_142_WINDOW_AND_PROBE_LIMIT/REPORT_ZH.md) 小负质量非临界排除至1/800，深移动临界点没有证明存在或排除；[R138](ROUND_138_QUANTITATIVE_NONCRITICAL_IR/REPORT_ZH.md)、[R143](ROUND_143_EXPLICIT_EPR_VOLUME/REPORT_ZH.md) 是真正非临界强备选定理，不降格冒称临界 PASS。 |
| E | STANDALONE THEORY + DETERMINISTIC CHECKS ACHIEVED；正式 Gate E 未完成 | [全史盲道与Fisher系数](E_PREP_M2_CAMERA_FISHER/REPORT_ZH.md)、[有限时滞弱 λ 与检测](E_PREP_M2_FINITE_LAG_WEAK_SENSOR/REPORT_ZH.md)、[最优测量方向](E_G_OPTIMAL_SENSOR_SELECTION/REPORT_ZH.md)；[静态16/16](E_M2_STATIC_FISHER_REPLAY/README.md) 与 [动态矩阵40/40](E_M2_FINITE_LAG_GALERKIN/README.md) 两格点交互非高斯示例验证。真正全史 no-go、定量 allowed 通道和 same-resource comparator 已成；原 Phase04 确认性 interacting window/scale 未执行，不假称 formal PASS。 |
| F | CONSTRAINED DISSIPATION SUB-GATE PASS；独立真实临界复现未执行 | [M3实际模型协议](F_M3_ADAPTIVE_SCAN_POSITIVE_KL/REPORT_ZH.md) 真实自适应 h=2 spin updates 两端局部 KL 严格正、全反扫描 protocol 耗费广延、互易正确空白；[M2曲率逆问题](F_M2_CONSTRAINED_HIDDEN_DISSIPATION/REPORT_ZH.md) 原冻结形状兼容类 inf=sup 正确；partial curvature-only 达界明确，不混用 partial full law。[F检查](F_ANALYTIC_CHECKS/README.md) 4个 K actual cycle rates、10/10 even curvature。未在原同无量纲 critical camera 做独立确认，不算正式 Gate F 复现。 |
| Q | DEFERRED，原规定的先决条件不满足 | 必须 C、D、E 核心通过且 Phase05 确认完成才开始量子。D 未过，E/F scoped；未搭 Lindblad 模型、未花量子积分、未用经典隐状态或形式量子相对熵冒充非经典差异。 |
| G | 技术复现和主张审计完成大部；原 headline GATE G 未通过 | [清洁回放](G_CLEAN_REPLAY/README.md) 80/80，20/20 upstream hashes，119 source file manifest；关键 E/F/R122 JSON 字节一致。[查新审计](G_NOVELTY_AUDIT_ZH.md) 明确区分已有现象与可保留增量。[备选真实定理论文](G_MANUSCRIPT/MANUSCRIPT_DRAFT_EN.md) + [补充证明](G_MANUSCRIPT/SUPPLEMENT_PROOF_MAP.md) + 可复现图。原临界主张不满足，不以备选稿件冒充原 Nature/NP 成果。最终仍待 proof reviewer 独立全审、原历史数据和当前补充证书的完整条件检查。 |

## 科学问题的一句话回答

原零外场固定 drive 的真非平凡 shifted critical point 到底存在还是不存在？**截至当前不可判定**。已证明 R≥10⁶、0≤−τ≤1/800 内原真实稳态非临界，但 .15625 与 .234 是保证范围的125与187.2倍；保证端点不等于 phase boundary。最新 independent method-obstruction 表明原 separated-cost thermal probes 的任意确定性核形/时间优化也不能覆盖这两个深点，因此这不是多跑相同算法几批即可修复的工程 bottleneck。

## 研究价值保全

1. 原真实 3D M1 noncritical theorem：真实全态 EPR Θ(V)，正确匹配物理时钟的 finite noisy IR movie KL≤A(m/V)^η，η>0。因此不是只论 generic coarse-graining hidden dissipation，而是 explicit original nonlinear drive 的 quantitative theorem。
2. 同箱原 R3, I_A≤50.166842<50.730700≤I_B μnat，具体20%错误阈值和低错误 Chernoff 次序均严格。只限定原连续 active stationary protocol。
3. M2 全历史完全 blind 的 even camera 与同资源 allowed camera 的 true Fisher selection，固定 h 的 λ² recovery，λ⁻² detection 及 generalized eigen observation design；在同一完全反序可逆的记录，通过 known physical class 唯一推断总耗散。
4. 原自适应非互易 Ising M3 的严格 reverse-scan local arrow / extensive protocol lower。只叫 path irreversibility，不声称真实物理热或临界独立复现。

## 验收规程

没有降低 gate 门槛。原 D 的正式检测指数、实际奇异 EPR、真临界联合物理族、独立 z 和 θ、多个 ξ 与 L/ξ 的 confirmation 均未满足。原 F=0 与独立 compensated field/mass path 必须保留两个独立报告，绝不能混合。原 archive 置信事件没有被新摘要替换。备选稿件只在真实论据范围提出科学贡献，不保证期刊接受，不自动投稿。