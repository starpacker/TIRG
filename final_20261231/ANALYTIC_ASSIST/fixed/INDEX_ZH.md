# 固定负质量的结论与未决项

对照主线 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md)。原 M1、物理尖球、真实驱动 $a=.18\sqrt3$、零外场，$\beta=-\tau\in[0,.234]$，$V=R^3$。空间平均归一，$q=\int X$，$Z=\int X^2$，$G=\int|\nabla X|^2$，$\kappa=k(q)/{\rm Var}(q)$ 用真实零模边缘 Stein 核。

**Gate D 仍为 INCONCLUSIVE。** 下面的常数适用于充分大盒，没有给出最小盒长。相机单盒判别见[总入口](../README.md)，不能外推为临界指数。

## 可直接用于主线的界

| 真稳态量 | 全质量窗结论 | 证明与限制 |
|---|---|---|
| 平均场 | $Eq>.04$，$\beta=.15625$ 时 $>.47$ | [单点证书](../fixed_bias/BIAS_ZH.md)和[真实长窗](../fixed_bias/PATH_ZH.md)，允许绕有偏均值临界 |
| 均方场 | $EZ>6\beta+1.04$ | [加强证书](../fixed_bias/CLOCK_GAP_ZH.md)和[标量压缩](../fixed_bias/ENERGY_ZH.md)，只保留零模对角时可取衰减率 .17 |
| 单时刻梯度 | $E_xG(X_t)>.3459$，$\Pr_x(G\le .345)\le e^{-cV}$ | [逐时证明](../fixed_bias/THERMAL_ZH.md)，任意初态、充分晚的时刻 |
| 加权梯度与正交形变 | $E[G\kappa]>.118$，$E[\Lambda\kappa]>2.055$ | [反射耦合](REFLECTION_ZH.md)与[末态熵预算](ENTROPY_LOAD_ZH.md)，不预设时钟 |
| 同一组加权量 | 下极限至少 .3459、6.02447112 | [任一指定非负时钟次指数](../fixed_bias/CLOCK_OR_LOAD_ZH.md)时成立。两种分解的正项不可相加 |

真实 Green–Kubo 时钟 $T_q$ 保留协方差符号。[无权时钟界](../fixed_bias/CLOCK_GAP_ZH.md)给出易感度 $\chi=V{\rm Var}(q)$ 发散时，至少 7.96% 的积分灵敏度平方来自随状态变化的部分。若另有 $R_F/\chi\to1$，则 $\liminf T_q/\chi\ge1.0865$。[慢分区](../fixed_bias/SLOW_SLICE_ZH.md)允许隐藏响应异号。[可观测时钟](../fixed_test/OBSERVED_CLOCK_ZH.md)与[多重性定理](../fixed_test/MULTIPLICITY_ZH.md)给出指数级抵消所需的真实慢方向数量，未排除其存在。

## 仍缺哪一步

[正交恒等式 (4)](../fixed_bias/ORTHOGONAL_WARD_ZH.md) 中的正载荷已经有显式常数。若主动响应相对易感度消失，条件电流、零模条件涨落和高模反馈合起来必须支付这个量。尚无足够小的联合上界。另见[真实响应恒等式](../fixed_test/RESPONSE_WARD_ZH.md)、[条件电流代价](../fixed_test/HIDDEN_COST_ZH.md)和[局域四阶代价](../fixed_bias/LOCAL_RESPONSE_ZH.md)。

[全切向矩阵](../fixed_local/QUENCHED_ZH.md)的耗散修正随体积减小。[对数 Sobolev 证明](../fixed_local/POLYLOG_ZH.md)将净收缩推进到 $\beta\le c(1+\log V)^{-2206}$，仍不覆盖固定 .15625、.234。[瞬时梯度试探](../fixed_test/GRADIENT_UPPER_ZH.md)和[条件化障碍](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md)说明两条简化路线的局限。未证关联长度能否发散、两个物理信息指数或 $Jp$ 对 $J^2$ 的主导性。未新增物理积分，未读取确认集。

复算命令和已核验回执见[总入口第 5 节](../README.md)。脚本只复核选定的算术、恒等式与实现，解析证明仍需独立核阅。
