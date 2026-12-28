# 原 R3 D3 有界门：直接 signed static 源的低阶精确负结果

原 H=0,r=u=1,g=.02,R3，真实原相机 detector variance 从 archive support/sensor.json 精确十进制录入；使用略小于上轮 V_upper 的 V_exact=1/q+s，因此 gate 支持仍在原 D3 内。只读 original g4/density/source archive，无任何实际物理运行、无校准分支。此处只有 **静态** 电流，不能转作 h=.004 有限间隔。原证书的上游数学、概率、数字前提保持。

## 1. 精确选定的 polynomial approximant

W_{−c}=X_a barX_b²，观测门 χ(p) 采用前一冻结 C4 源候选（≤2 RMS plateau, ≤3 RMS support）。对三腿 normal complex Laguerre 权 m=(1,2,0)，先前数学 quadrature 计算 c_n；明确将十进制系数舍入为分母 10¹² 的 *选定近似*；此处不假定它们等于真展开。径向 n 总和≤K。Detector conditional expectation 对每项精确给出 latent Fourier normal word w，并以 c_n(-1)^n/(n! V_i^n) 作为该腿系数：normal complex Gaussian conditioning 保持同一 charge；noise 精确 covariance 取 source decimal。负荷采用共轭。

真实 stationary IBP 的每项 static source 是 2Re[b_c :w: + ∂_{X_-c}:w:]。因为 actual b_c=−q_cX_c+D_c，Wick contraction q_c s_c=1 与 divergence **精确抵消**，剩 −2q_c :X_cw: +2D_c:w:。实际 D_c 使用原完整三次/二次 drift，含原零模比较中心 .824；没有丢弃 cutoff 外中间 pair。再加 actual Lφ（真恒稳期望0），φ=−2q_c :X_cw:/Σλ_{(c,w)} 抵消参考线性项。整体立方 orbit 合并后算 Gaussian exact L²（每个 orbit multiplicity 正确处理），使用原 848 orbit signed g4 重建、检查 norm≤.189791559169243914，同一残差球 ||ρ−g4||₂≤.345526233362120686；不引用另盒 density radius。

| K，总径向阶 | exact 有号 g4 center | exact polynomial radius | total orbit words |
|---|---:|---:|---:|
|0|1.213822920e−5|5.369559535e−4|1669|
|1|1.225077218e−5|5.085404169e−4|7928|
|2|1.227965894e−5|5.258354310e−4|21733|

这三个 exact polynomial interval 均远跨零。它们不是实际真门的 interval（还需另付残差）；注意原未门控严格 c source 有更强的联合逆与高阶证书，此处仅简单 Gaussian-gradient generator control，并非重建原大规模控制。K0 单独用原未门控静态严格区间（2Jc≥6.20433260e−6）乘上已选定 c000，能替代此处松 g4，但仍无法支付下节 gate approximation fee。

## 2. Direct analytic gate approximation fee，非仅 numerical quadrature

在观察比较 Gaussian 下，独立径向 p_i 为 Exp(1)。真实 noisy μ 的 L2 density radius≤原 latent σ=.4251917227372341（Markov contraction）。令 R(Y)=W_gate(Y)−W_poly,K(Y)，有

Eμ_Y|R|² ≤ Eγ_Y|R|²+σ sqrt(Eγ_Y|R|⁴),
|Eμ_Y[m0·R]| ≤ sqrt(U_c) sqrt(Eμ_Y|R|²), U_c=.000189530982018762940.

以上 real norm 按原 2Re 规范。R 是 charge-preserving W_raw × [χ_aχ_bχ_c−P_K(p)]；平方及四次方依照二项式直接展开。χ 在[0,4]/[4,9]/[9,∞) 为确定有理多项式或零；逐项积分 ∫x^j e^{-x} 用精确整数阶不完全 Gamma 表达式。e^-4,e^-9 由 exp 正 Taylor 和几何尾上包求倒数区间，所有端点严格 rational；向上整数 sqrt。全部真实 fee 条件上界如下（显示小数四舍五入，JSON 存 exact upper）：

|K|Eγ|R|²|Eγ|R|⁴|actual signed fee upper|
|---|---:|---:|---:|
|0|3.151185612e−5|9.734245178e−7|2.923721054e−4|
|1|1.757715149e−5|9.493212666e−8|1.678127623e−4|
|2|6.883485730e−6|1.114526607e−6|2.939068819e−4|
|3|5.748888190e−6|9.221222735e−8|1.598781350e−4|

所有 directed moment interval widths <1e−168。与独立 Gauss–Legendre/Laguerre 24/40 数值积分吻合。特别 K2 L²更小却 L4 反弹（多项式 far-tail growth），说明只增加 low-order truncation 不单调改善实际有号定价。K3 只算 exact residual，无完整 source；即使 polynomial sign 小误差，该 gate fee 已超过原严格无门静态下端约25倍。此失败不是物理不可能性的证明：只是当前简单 L² ball/低阶近似方法不能严格定号。后续真正有号 gate source 应避免把 boundedness 转换为高阶 unbounded polynomial 的 |.|⁴ tail 价格，例如直接利用 g4 signed density/curl equation 的 camera Laguerre 受限域测试，或有约束的 weighted approximants；未付的真实有限 h propagation 仍独立。Gate D 未通过。
