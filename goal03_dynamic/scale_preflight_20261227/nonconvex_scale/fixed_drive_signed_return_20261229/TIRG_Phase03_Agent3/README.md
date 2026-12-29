# TIRG Phase 03　第三协作者证明补篇

2026 年 12 月 29 日　|　三维 M1　|　原高斯相机　|　Gate D 仍为 INCONCLUSIVE

**关键进展是把投影流的非零性推进到了整部电影及连续检测成本。** 在 $R=3,4,5,6$ 的每一个固定相互作用盒、固定质量与 $u>0$ 下，排除至多有限个正帧距后，裸源 $(j,\ell)\to0$ 时有
$$
 \sqrt{H_A}\asymp |j|\sqrt{j^2+\ell^2}\asymp\mathfrak p\sqrt{H_B},
 \qquad I_C=2H_C+O(H_C^2).
$$
$H_C$ 为正驱动已知时的五帧放映方向后验二矩，$I_C$ 是正倒片 KL，$\mathfrak p$ 是驱动和放映均随机时 B 对驱动符号的后验二范。$j$ 指非梯度裸源，$\ell$ 指保守裸源。沿原方向 $j=\ell=-g$，在固定判错率下，独立重启和同一轨道连续定间隔采样都给
$$
 \begin{array}{c|cc}
 &A&B\\ \hline
 I_{\rm five}&\asymp g^4&\asymp g^2\\
 N_{\rm detect}&\asymp g^{-4}&\asymp g^{-2}
 \end{array}
$$
判别者可使用全部记录。连续记录的下界对任意固定正帧距和固定有限盒成立，匹配上界使用上述非退化性。这里没有量化 $.004$ 是否落在例外集中、弱邻域是否包含开发值 $.02$。隐含常数不随弱驱动方向变化，却可能随截断、质量、帧距剧变。

## 目标与目前证据

TIRG 要检验同一个三维相互作用固定点、同等观测预算下，两种测量能否给出不同的非零不可逆信息指数。设 $\tau_\xi\asymp\xi^z,\ I_C(\xi)\asymp\xi^{-\theta_C}$。须独立确定 $z,\theta_C$，证明检测代价相对弛豫多出的幂，并同时控制奇异耗散、解析背景、UV 与有限尺寸误差。特定机制候选为 $H_A/(\mathfrak p^2H_B)=\xi^{o(1)}$。即便此式成立，推出 $\theta_A-\theta_B=2(\Delta_E-\Delta_\sigma)$ 仍需 $\mathfrak p$ 的物理来源、标度及两机 KL 与二矩的同幂性。有限盒的弱驱动阶不能改写成 $\xi$ 的幂。

最近核对的联合报告 TIRG_Phase03_joint.md 给出 $R=3,r=u=1,g=.02,h=.004$ 连续主动稳态整片 KL 的条件界。单位为微纳特。

| 相机 | 条件下端 | 条件上端 |
|---|---:|---:|
| A | 0.00300222458 | 45.401278 |
| B | 53.18468921 | 141.191796 |

该盒的 B 严格强于 A。用 nat 计入对数，$\log I_A-2\log I_B\in[-1.893130,9.683510]$ 仍跨零。本补篇没有重估这些区间、增加样本或打开确认集。连续稳态、有限启动和 MH 链分开处理。

## 两条协作线可直接采用的部分

**投影流与响应谱。** 第一节两列同时检验，直接排除 $j\ne0$ 时靠调整 $\ell/j$ 消掉整个 A 二阶投影流。第二节把两个有界 A 测试和一个 B 测试传给原电影。第三节证明例外帧距只有有限多个，并给出固定 $.004$ 下四时间联合奇异值的残差认证公式。下一步只需找可认证的测试行，不能由瞬时非零推定冻结帧距。第四节的再生分段将任意长度电影的 A 平方 Hellinger 距离控制到 $Cmj^2(j^2+\ell^2)$，其中 $m$ 是帧数。B 的四阶场展开与联合报告交叉核验，两个模数下的 40 项全部相符。

**固定物理驱动与临界估计。** 以下附录不要求先把物理驱动取弱。每一项各有范围，均未给出临界定案。

| 压缩包内位置 | 可直接引用 | 尚缺 |
|---|---|---|
| bridge/physical.md，式 (2)–(5) | 原 A 五帧正倒差等于真实静态奇分数与两条正向传播构造的测试配对，带被动 Poisson 试探误差 | 真实 B 回归后余下的有号配对 |
| bridge/spatial.md，式 (1)、(4) | 整台 A 的 $H_A$ 可与 15 个非负积分块双侧比较，代价至多对数平方。14 个在 B 的边缘上，只有 $a,c\mid b$ 需 A 三模联合律 | 两条边缘和第三模混合条件矩、负反馈的真实幂 |
| current/current.md，式 (3)、(6)–(8) | 完整功率反序差的返回余量受两列 Gram 行列式控制。四时距可共用一个半正定约束，最小输入只需 $f_b,f_c,Lf_b,Lf_c$ 的等时 Gram 及均值 | 真实静态矩的包围与一次流响应的符号 |
| mass/phase.md、mass/shift.md，式 (S7)、(S9) | $R\ge4$ 时指定反馈组 $Q_0\gtrsim R^{-4}\max P_i$，并控制给定其他模路径和 B 读数后隐藏相位的条件方差 | 该组与其余低模的有号抵消 |
| kl/tail.md、kl/control.md | 只假设有限二矩即可将 KL 偏离 $H$ 的幂归结为稀有正片逼近倒片的代价，另有适应漂移能量的等价表述 | 临界族上的尾部代价及连续记录的统一控制 |

最先值得复用的两个结果是第三节的定帧距认证和第四节的连续下界。后者的全场刷新概率可能极小，推进临界极限时须找能保留反号对称性的局部条件控制，不能直接宣称该常数次幂增长。

## 复算与来源

本补篇核对原路线图、TIRG_Phase03_angular 和后续 TIRG_Phase03_joint。协作仓库 [starpacker/TIRG 研究分支](https://github.com/starpacker/TIRG/tree/research/critical-field-calibration-20261227) 已核对至 [18f3b6d](https://github.com/starpacker/TIRG/commit/18f3b6d75451ffbfe3551baee3e7311ed00d240f)。其中 [76df5ee](https://github.com/starpacker/TIRG/commit/76df5ee1d622f109eff897e7edc7a209d19e7b19) 是响应计算输入，[7fe9e04](https://github.com/starpacker/TIRG/commit/7fe9e04fd0b92b005552e5e03478642ecd13bdfb) 的谱反例限定了冻结帧距主张。联合报告与这里的 B 结果重叠，只作一次物理证据计算。

解压后进入 TIRG_Phase03_Agent3 目录，运行 **python3 -B verify.py**。需要 Python 3、NumPy、SciPy、SymPy。八个核心检查记录在 CHECKED.txt。另运行 **python3 -B rays/cross.py** 核验共同报告，**python3 -B rays/regen_check.py** 用有限状态链检查再生分段、反号对称与 Hellinger 拼接。记录分别为 CROSS.txt、REGEN.txt。符号复算验证有限代数，辅助链只作公式检查，解析引理仍以正文证明为准。校验清单为 SHA256SUMS。

正文在 rays/rank.md、fourth.md、weak.md、exception.md、detection.md，按此顺序阅读。其他附录按局部符号独立阅读。
