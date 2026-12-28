# 原零场 R3：指数径向 taper 的典型 D3 exterior fee 与 signed source

原 r=u=1,H=0,g=.02,R3、h=.004、原相机读数和 density 证书，不借用校准盒，不采新物理、不读确认。固定数学候选 λ=.1,.25,.5,1,2，额外 .7/.85 仅数学敏感性，不基于真实有号结果挑选。Wλ=Y_a barY_b² exp(−λΣ p_i)，p_i=|Y_i|²/V_i，V 来自 archived exact detector noise（小于原 D3 阈定义的 V_upper，故实际 D3^c 是其外域子事件，以下以更大的 D3^c 价格）。指数门非紧支持，原中帧 D3 再乘指示截断；外域超阈 Σp≥9，绝对尾部显著缩小。

## 1. 严格 exterior fee（未有实际 tapered 全域配对）

用原 L² density radius σ，在 Gaussian 相机比较律下 p_i 独立 Exp(1)。对 r=1,2，\gamma(F^r) with F=2VaVb² p_a p_b² exp(−2λΣp_i)1_D3^c，等于三个全积分之积减三个截到9积分之积（形状整数，rate 1+2λr）；每项由 factorial×exp(−rate·9) finite polynomial 精确 directed rational 计算。由 EμF≤γF+σ sqrt(γF²−(γF)²)，并用原 h 真实传播 exterior proof 的 p_U=.005920676775633634、d4,l,J/h 上包，得到：

|λ|y_U|真实 finite-h exterior absolute fee U|仅数学 leading coefficient 缩放的旧 a_h/(1+λ)^6 |fee/nominal|参考 W²保留|
|---|---:|---:|---:|---:|---:|
|.1|1.88396e−5|7.38422e−4|5.17775e−6|142.6|.3349|
|.25|4.84991e−7|1.18478e−4|2.40457e−6|49.27|.08779|
|.5|1.85556e−9|7.32835e−6|8.05285e−7|9.100|.015625|
|1|6.12046e−14|4.20883e−8|1.43323e−7|.2937|.00137174|
|2|2.08375e−22|2.45580e−12|1.25826e−8|.0001952|.000064|

数学敏感性 .7 fee8.91509e−7 vs baseline3.80017e−7 (2.35×)，.85 fee1.91318e−7 vs2.28806e−7 (.836×)。选择 λ=1 提交 exact source row，仅据上述 tail/nominal tradeoff 和 λ2 更严重 attenuation；**实际 tapered full signed pairing 不等于 baseline**，因此这一 exterior fee 是有价值但不足以给 D3 正下端。

## 2. Geometric Laguerre source 与精确 approximation 价格

Generating function 给 c_n=λ^n/(1+λ)^{n+m+1}，m=(1,2,0)，detector 条件后 latent 归一 Laguerre 系数再乘 (s_latent/V)^n，原 physical W m 阶因子正确保留。更直接：Eη[Y^m exp(−λ |Y|²/V)|X]=X^m(1+λs_noise/V)^{−m−1} exp[−λ |X|²/(V+λs_noise)]，负 charge 取共轭。只用原确切 detector 方差，不把数学 reference 当实际动力学。总径向 n≤K，选择 polynomial 及 Gaussian gradient IBP control 与上一次完全相同，actual L 保留原完整漂移。真实 g4 848 orbit exact signed center，same radius .345526...。所有结果见 JSON，K2 static source 的中心/半径依次：

λ=.1 (7.42660e−6,3.01920e−4)；.25 (3.49776e−6,1.43454e−4)；.5 (1.18727e−6,5.95540e−5)；1 (2.13709e−7,1.67705e−5)；2 (1.88623e−8,2.37108e−6)。原 simple g4 ball 均不能定号。固定 K0..4 approximation residual 通过 exponential×polynomial 完整 Exp rate 积分得 exact rational Eγ|R|²/Eγ|R|⁴（无需截断或 quadrature），用真实旧 current L² upper 与 σ 定价。每个 λ 内最低 fee 分别2.23883e−6、4.13698e−5、5.01504e−5、1.73397e−5、4.38688e−6。λ1 的 K0..4 fee 1.73397e−5,1.98107e−5,3.71314e−5,7.47825e−5,1.45722e−4，L4 polynomial tail 随阶增长，比实际 tiny target 更坏。即使 exact band 将低阶 source 本身价格降低，门近似余项仍须另外付，不可将 polynomial sign 当全门 sign。

### Verified band-compatible exact source handoff

`EXP_LAMBDA1_SIGNED_SOURCE_ROWS.json.gz` 两列 λ1 K1、K2 与原 band schema 相同，21732 nonconstant neutral orbit rows，实际 rank frequency counts 2:3,3:4,4:81,5:75,6:1609,7:278,8:5995,9:605,10:13082（JSON rank_counts 字段只枚举旧≤8，但 rows 保留全部）。Exact Gram、direct signed D′ inverse matrix、zero constant 和 g4 centers 均有 rational string。该 source 仅静态，source-aware inverse 待 parent 与 verified matrix 联合，尚未定号。K1 center2.19364e−7 radius1.43658e−5；K2 center2.13709e−7 radius1.67705e−5。

## 3. Exact direct hidden Wick residual（partial D_c term，尚非全源）

将 D_c 的完整 normal Fourier words 分成 visible 三 conjugate pairs 与 hidden。按 hidden word h、visible 每腿 charge 合并，再做隐藏正交 Wick norm和可见角向平均。结果 E_hidden,angle |D_c|² 恰为16个 radial coefficients、总阶≤3，以单点完整 Wick norm exact fixture 核验一致 0.04228815591192514。把 detector-averaged residual barWλ−barW_K 的 exact 二次项 [C exp(−Σβp)−P_K(p)]² 乘该 radial polynomial 与 p_a p_b²，逐项 gamma积分，全 rational。λ1 K0/1/2/4/6 的 2||D_c R||₂ 分别 .000254708,.000225610,.000187441,.000111568,.000057530；简单 |g4|+ε Cauchy 费用 K6 尚为3.07967e−5。此为 **D_c R 单项上包**，不含 exact Gaussian-gradient residual correction 对其它方向的 D·∇φ，不能从它宣称完整电流有号或 physical finite-h。该 direct L² 路线未立即改善整体费；需要真正 signed band projection 或直接 bounded analytic source under density equation，而不是继续抬多项式阶。

结论：指数门已把 D3 exterior absolute tail 降到 λ1 约4.21e−8；这是真正数学改进。实际 tapered source 还无法定号，且真实 h propagation 仍未支付，Gate D 未通过。
