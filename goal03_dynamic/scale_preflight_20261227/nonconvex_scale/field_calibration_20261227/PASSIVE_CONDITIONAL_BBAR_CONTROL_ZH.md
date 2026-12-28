# 独立连续校准模型：省略条件平均导数的严格控制恒等式

本阶段只使用 R3–R5 原已校准 r,u 的偶对称被动 Gibbs 参考积分；不改变原始离散 MH 结论，不采集任何新物理数据，不开封确认集。不是实际主动系数或额外临界指数验收。

固定低均匀模 x、高模 y，真实 `bbar(x)=E(β0|x)`。原主动源 F_g−div 的补偿：
`a=Q(F_g−Lχ̂−bbar U_x)`，其中 Q 为条件去均值。对任意冻结近似 w(x)，`a_w=Q(F_g−Lχ̂−w U_x)` **严格条件中心**，且
`||a−a_w||²=E[(bbar−w)² Var(U_x|x)]≤ E[(B0+B1x²)(bbar−w)²]`。
不需要 bbar 的插值导数。令 A_y=-L_y 为真实条件被动高模 generator；对可积多项式 ψ，E[A_yψ|x]=0。条件 Jensen 给出严格
`||a−a_w||²≤E[(B0+B1x²)(β0−A_yψ−w)^2]`。
其中 B0、B1 来自已核验两尺度 BL 证书。新的右端是**全 Gibbs 的多项式矩**，不再是逐 x 条件积分误差。若 ψ=(g/2)Σ|y_k|²，所有高模 K 波动由分部恒等式精确消除。更强试验 ψ=Σ_s(c_s+d_s x²)E_s，E_s 是高 Fourier 壳平方能量；其 A_y E_s=2Σ_{k∈s}Re(y*_k G_k)−2n_s。多项式 w=w0+w1 x²+w2 x⁴。

以既有无方向 Gibbs Sobol 两套 512 节点交叉冻结系数，固定 energy basis、正则 1e−4：

|尺度|数学根0：加权残差 RMS|根1|
|---|---:|---:|
|R3|.00407|.00425|
|R4|.01203|.01272|
|R5|.02851|.02661|

这是 Jensen 右端的**数值静态显示**，不是总体界。已计算严格 Gaussian 比较参考 m=2.9 的 exact rational Wick 平方矩，R3 .004996/.005198、R4 .013499/.013683、R5 .032513/.033209。Fourier quartic kernel 的 Wick Gram 可拆成三/四重卷积；逐项整数 pair convolution 不依赖 FFT 或浮点求和，独立小格直接枚举核对。g 采用冻结模拟代码的 binary64 解读，r 使用校准十进制、u=R/3。Gaussian 直接 HC L4 envelope R5 约 .384，过松；真实 Gibbs density ratio 仍待严格定价，需要更好的 charge-block contraction L4。禁止将 Gaussian 或静态 QMC 当作真实总体。

这一方法同时避免了 bbar′ 的 spline 误差及逐条件归一化，并提供可复算多项式目标。与中性条件逆算子的严格 2η 谱隙及 signed PSD sandwich 互补；不自动证明 R5 残差或 Gate D。
