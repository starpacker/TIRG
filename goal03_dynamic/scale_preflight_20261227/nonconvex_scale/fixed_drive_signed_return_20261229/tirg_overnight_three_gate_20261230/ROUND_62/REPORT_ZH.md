# ROUND 62 — 原完整五帧实际 detector 的严格相位鲁棒区间（不是弱信号近似）

2026-12-31 07:31–07:34 Shanghai。Gate D OPEN。原 R3 连续稳态、真实 g=.02,H=0,原 h=.004 五帧及原 detector variance。R61 只在数学弱 extra 子电影证明相位系数；这里返回**实际原 detector amplitude=1 的完整五帧**，利用原已认证物理 witness 得严格 IA<IB 及独立最优 Chernoff 误差指数排序的 phase robustness。没有新的物理积分、采样或确认集；追加噪声+相位只作数学数据处理，绝不改变真实验收协议。

## 1. 真实不可逆 witness 的正交虚部上界，原证书可直接转移

原 [density_tri_variance/PROOF.md](../../../../../density_tri_variance/PROOF.md) 中完整四边平均纯复三角 polynomial
Z=(1/4)Σ_{r=0}^3 Σ_i w_i[Y_{j,r}Y_{k,r}Y_{i,r+1}−Y_{i,r}Y_{j,r+1}Y_{k,r+1}],
三模互异且不共轭，w_i 原固定实权。O=Re Z 是原不可逆见证，P 正向、Q 原反向，O∘R=−O。同样 O_I=Im Z 反序取负。保留原 [density_tri_sharp/PROOF.md](../../../../../density_tri_sharp/PROOF.md) 的真实定价全部上游条件：
E_P O≥L=.000011508098131048195，
E_P O²≤M=.000005221195113619266，
I_A≤U=.000050166841455940633973，原 R3 如 [94ecc4c3终验](https://github.com/starpacker/TIRG/blob/94ecc4c3c5a873cb8700468b95049cd94d91d687/goal03_dynamic/steady_order_20261227/tirg-direct-rank-20261227/TERMINAL_REPORT_ZH.md)。

关键补充是 **E O_I² ≤ M_I=.000005896986652412391**，即较早的 density_tri_variance 通用上端（不是使用更尖的 density_tri_sharp）。逐项检查：
* 同一个 complex extension K_r、H_i、Φ_r（无需重算动力学）。实或虚部的正向复鞅二次变差率均为 Σ|H_i|²，因为 d[M_i,M_j]=0、d[M_i,bar M_j]=2δ_ij dt。
* 初值二矩界 |Φ_0|² EΠ|X_i|² 同时适用于 Re 和 Im，漂移配对只用 |H·D|≤|H||D|，全部单边径向矩、Hölder 以及鞅/漂移交叉上包完全不变。
* 条件独立圆噪声的不同噪声槽组正交，组内伪二矩 zero，各组 Re/Im 二矩相同，原 noise sensor 上解释可一字不变。
因此原老 proof 的四项 .000004580563438414482、.000000930678764501471、.000000106942782210993、.000000278801667285447 对 Im 同样成立，直接用原较保守的合计 M_I。没有将后来依赖具体实部 cancellation 的更紧常数误用给虚部。

## 2. 完整电影的相位扰动与联合加噪证书

每个复观测模的五帧同时旋转一个独立 wrapped Gaussian 相位 θ_i，方差 v_i。对应三角复数 Z 总相位 Ψ=θ_a+θ_b±θ_c，方差 v=Σ_i v_i。额外相位独立于真实原读出；原观测反序与旋转交换。O' = cosΨ O − sinΨ O_I，正向均值 ≥ e^{−v/2}L，第二矩 ≤(1+e^{−2v})M/2+(1−e^{−2v})M_I/2。混合交叉平均为0，不要求 O 和 O_I 独立或同分布。

可同时数学追加独立圆 Gaussian 噪声，使原方差乘 t∈[1,1.2]。ROUND51 archived sensor 分组的 degree-k price N1=.000000274204671912634,N2=.000000004574258800880,N3=.000000000022736571934 对 Re/Im 同时成立（正交且伪二矩零）。定义 M(t)=M+Σ (t^k−1)N_k、M_I(t)=M_I+同项。先加噪再相位旋转，正向均值仍 e^{-v/2} L，二矩 ≤M(t)+v(M_I−M) 因 (1−e^{-2v})/2≤v。A 相机相同数学数据处理，IA≤旧 U，无需任何弱探测近似。

使用 antisymmetric O' 的原 posterior Jensen bound，及 e^{-v}≥1−v，
I_B(t,v) ≥ 2(1−v)L²/[M(t)+v(M_I−M)] .
独立最优误差 Chernoff C 的 R52 真实证书同理：
C_B(t,v)≥(1−v)L²/[2(M(t)+v(M_I−M))]，C_A≤U/(4−U)（更一般的 symmetric reversal Chernoff relation 上端经 data processing 继续成立）。
因此取完全有理数即可证明原实际 full detector 的严格 KL 与 Chernoff 排序同时存续。以下两个参数上限均包括较小值：

|t 最大方差倍率|v 最大总相位方差 (rad²)|KL 严格 gap 下界 (nat)|Chernoff gap 下界|
|---:|---:|---:|---:|
|1.00|.0098|2.63646e−9|5.01821e−10|
|1.05|.0074|3.69109e−9|7.65476e−10|
|1.10|.0050|4.51880e−9|9.72403e−10|
|1.15|.0026|5.12105e−9|1.12296e−9|
|1.20|.00028|9.70850e−10|8.54161e−11|

原无额外加噪 t=1 时，即使有共用逐模相位 jitter 合计 RMS sqrt(v) 约 0.099 rad (5.67°)，完整五帧严格 A<B 的原有条件证据仍成立。与 R61 极端弱 extra 结果不同，这里是 full original detector 的鲁棒性。在 t≤1.10 下总 RMS 仍可约4.05°。真实 per-mode RMS 需平方和在表门槛内；相位各帧共同，不声称独立 per-frame jitter 与此同效。Chernoff result 是独立电影 asymptotic 最优错误率指数，不是20%有限样本需求排序。各阈值及 Gap 用 Fraction 精确运算；不调用新 solver 或 sampling。

## 3. 物理边界、复算

原 R3 真正固定驱动、固定有限帧距的严格排序现在具备有限、联合 readout-noise/phase nuisance robustness。**不**能由它推断真实临界族存在、不同 z 或 Jp 主导；真实 A/B 观测相位与物理算符分开。Gate1 原 R4/R5 解析创新控制后的四个实据提示现有窗口正恢复，但未严格排除/证明临界。Gate2 真临界族仍未证，Gate3 独立 z、θ 和 J²/Jp、奇异 EPR 仍无。原所有上游条件不变；不改模型、接受条件、h 或 detector，不访问确认集，不做新的积分。

复算：python certify.py。RESULT.json 为每个矩形的完整 exact fractions。
