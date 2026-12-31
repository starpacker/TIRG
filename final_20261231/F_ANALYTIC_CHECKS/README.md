# F 确定性数值/代数复核

不启动任何新的 M3 或 M2 荷载动力学；不使用确认集。两条回执验证 F 独立理论结果：

- `m3_cycle.py` 按原 [arXiv v2](https://arxiv.org/html/2606.06981v2) 的 pre-update adaptive cone 直接枚举四条边 rate ratio，和闭式 affinity 在 K=0,.1,1/2.53513,1 的四个点一致。λ=0 的环 affinity 为零。原文 λ=.1 的 T_c 估计处，A≈−.28387439，q≈.02776944，局部 KL 保守下界≈9.36×10⁻³⁵ nat（很弱但真严格为正；未实际采集/估计 KL）。
- `curvature.py` 使用 E 上轮的同一 two-site quartic Gibbs 静态求矩，在原非高斯四变量 generator polynomial algebra 中直接算 <f,L²f> 和 ||𝒜 f||²，独立用完全反演可逆的两个 even 读数协方差曲率恢复隐藏总 EPR。两网格 .1/.05、g=0,.1,.2,.3,−.2 共10/10 一致。以细网格为例：

| g | 真完整 EPR 直接 | 仅 even curvature 恢复 |
|---:|---:|---:|
| 0 | 0 | 8.88e−16 |
| .1 | .119481062390613 | .119481062390612 |
| .2 | .477924249562451 | .477924249562450 |
| .3 | 1.075329561515514 | 1.075329561515514 |
| −.2 | .477924249562451 | .477924249562450 |

g=0 的严格零由数学定理，double residual 不是耗散。g 与 −g 的 even 全历史相同，非零总 EPR 相同；上表仅 deterministic 示范受约束可辨识的 math identity，不是实际测量曲率精度的新数据。曲率 sharpness 条件见 F_M2_CONSTRAINED_HIDDEN_DISSIPATION。

复跑 `python m3_cycle.py`; `OPENBLAS_NUM_THREADS=1 python curvature.py`（后者 import 上一轮 E 的 lag_replay 求矩函数，NumPy/SciPy）。M3 给真实 rates 及 reverse protocol 的非平凡局部机制和 reciprocal null，未得原冻结临界独立复现。F constrained dissipation 子项已得精确 optimum；正式 Phase05 仍未启动。