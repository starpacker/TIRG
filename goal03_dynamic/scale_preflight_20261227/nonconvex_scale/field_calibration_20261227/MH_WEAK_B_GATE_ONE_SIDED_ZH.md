# 原 MH 单边：单侧门控定价的严格改进与真实漂移子项

设 a=alpha*1(ell<0) 是**真实**接受权重，0<=a<=1。参考 T_l=W_l P_l 只使用线性提议均值及符号联合局部5次+B1；和真实 T_t 使用同一 Gaussian noise。无需将真实 a 换成参考 gate。逐点 (a T_l ≥ (T_l-|T_l|)/2)。因此 (E_mu[aT_t]≥(E_mu T_l−E_mu|T_l|)/2−E_mu|T_t−T_l|)。Gibbs 密度 CV 作用于源 x 的条件均值 (M(x)=E_eta[W_l P_l])，不是完整噪声范数；(E_mu T_l ≥ E_
u M−CV|M-E_
u M|_2)。

通过同噪声 Wick 对应，参考 W 的168项和局部 lower chaos 精确交叉匹配得 (E_
u M in [-3.35781345,-3.35779974]10^{-6})。再在全部高阶、低阶对角噪声 Wick monomial 配对，仅匹配噪声次数与反演 Fourier 指标，源继续交叉收缩：14,733,768 条贡献、11162784 个 degree8 源系数。去掉0阶后 guarded centered L2 上界4.674786e−6（远小于此前代用2.169e−4）；0阶方差与独立实数均值平方相符。另对参考 degree8 无收缩项使用 charge-block 对称张量 Gram diagonal 改进，上界由5.37712e−5降到2.33259e−5，完整参考 L2 上界2.11431760e−4。

据守卫上界，(E_mu T_l ge -6.505597e−6)，(E_mu|T_l|le2.54896287e−4)，单侧 reference gate lower −1.30700942e−4，原余量 .0003398630565 之剩余物理余量 .000209162114，转成 Gaussian 真实差异参考 L2 **预算 .00017349610**。大幅扩展真实项预算，不依赖 gate 近似，仍需严格定价全部实际偏差。

已获得的真实差异子项（全部 Gaussian reference L2）：
- W一阶均值变化 × P_ref 11.04e−6 守卫（前轮）；
- W二阶 × P_ref 7.799e−6 定向；
- W_l × reference B3 21.003381e−6 独立数学严格 MGF；W1×B3 8.839457e−6，Wq×B3 4.719187e−6（独立严格界，上游 W1 证书守卫条件保持）；
- 局部 Pshift 尾及 W1/Wq×全部局部 shift 11.682416e−6；W_l×一阶 η2 4.254906e−6；η1 7.604257e−6；全为独立数学定向上界。
- W_l×一阶源均值 degree5：(h²/12〈[Q²+vQ+c−2N]f,Πx³〉)，v=2hN,c=2hΣQ。保留源 η 收缩常量，整数精确配对重算得 .682319e−6。
- W_l×一阶源均值 degree7 28.426454e−6（独立精确 raw mask/有理 tensor flatten directed 上界）。
- W_l×实际 quintic mean shift 13.402206e−6（独立严格基矩及空间 creation/annihilation bound）。

当前上述三角和约119.45e−6，仍剩约54e−6 用于 (W1+Wq)×actual quintic shift、最后的系数/同噪声舍入审计及边界。Agent 正在独立验算最后交叉项。不可把部分 gate lower 当完整单边通过，更不是四步启动、五帧KL、跨尺度 Gate D。原始离散/连续/独立静态校准协议仍分离。
