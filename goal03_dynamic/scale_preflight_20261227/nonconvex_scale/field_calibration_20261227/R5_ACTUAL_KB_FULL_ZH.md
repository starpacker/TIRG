# 真实 R5 完整静态弱 B 系数：六项全部严格排零

**限定：** 独立校准连续模型的有限 R5、真实 binary 参数、偶被动 Gibbs、实际冻结 B 三配对的一阶弱静态系数。不是有限驱动的主动五帧 KL，不是跨尺度 θ，不是 Gate D PASS。原零场离散 MH、确认集、物理数据未变。

此前 pair4/pair5 四项排零；pair2 剩余上界约 +.023。此次两项独立数学改进：

1. **二级 Poisson control。** 第一级残差中明确可展开的 degree2/4 rank0 monomial 部分 Q2 被直接作为第二 Gaussian Poisson 源；其它 appended ranks 完整保留。第二级 exact rational residual 用同一有号 Wick 混合 overlap；秩间交叉仍保留。C 的残差 SD 从 .0870246 到 .0676446，corrected mean −.153970731165，严格 C 上端 −.108403229356。两级真实 binary 与 decimal 生成元差分别用 `||x·∇h||_2` 以及 `||:x³:·∇h||_2` 定向计费；第二级 residual SD 由 Dold−Q2−Dnew 三角不等式付全。另为全部 6 个 C 显式支付 actual native camera rate bridge <1.14e−12。
2. **有号合并 flux。** 共同负散度号 δ，a=δY,b=δF_b，P 为真实梯度正交投影。对 t=.6，`〈PY,PF_b〉≤||P(Y+tF_b)||²/(4t)≤||Y+tF_b||²/(4t)`。实际高模 514 个、全立方对称、exact charge block source，先在相同 charge 合并 a、t²b、2t 有号 cross 后才平方。真实 density p6 比较与低模正交 norm 另计，native rate bridge 在合并范数中加回；两根 inverse 上界 .096408804354/.096342855114。原负下界仍有效。

合并所有误差后的**完整静态系数**：
| 根 | pair2 | pair4 | pair5 |
|---|---|---|---|
| 0 | [−.310880984,−.011994425] | [−.323424863,−.010638010] | [.163541168,.477529396] |
| 1 | [−.310834012,−.012060374] | [−.323368115,−.010703673] | [.163599730,.477491268] |

全部 6/6 排零（最小裕量 .010638010），包含完整 inverse response 而不是主项 C。负结果保留：double Stein Gaussian SD 太大（联合标量区间约[−.4847,.1909]）；conditional 高模 Jensen normalizer 未改善旧界；因此不采用。

复算：`python passive_R5_C_second_poisson.py`；在 fn_field_R5_primal 完成 joint_flux_bound 的 hash 核验后运行 `python passive_R5_KB_full_assemble.py`。完整数值以 JSON 为准。
