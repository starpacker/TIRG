# R5 原冻结被动 Gibbs 密度高阶 Lp 证书与 residual transfer

与 fn_field_R5_density 基础 p=2 证明完全同一模型；仍使用实际二进制冻结值 r,u,a，Gaussian 质量 a=2.9078145815721927。归一化常数使用独立 exact Taylor 下界 Z≥1414.740410065675（向下于 BINARY_PARAMETER_AUDIT.json 原已验证值）。不改变物理状态、参数、目标量或 gate，不购新物理数据。

令 w_a=exp(−U_passive+U_a)，D=w_a/Z。任意 p≥1，改 Gaussian 参考质量 c 后
```
E_{ν_a} w_a^p = (det(K+a)/det(K+c))^(1/2) E_{ν_c} exp(avg[A φ²−U φ⁴]),
A=((p−1)a+c−p r)/2, U=p u/24.
```
逐 shell Gaussian BL 正算子与原 p2 相同，在 21³ 无 alias 网格上使用 K-shell cuts [81,45,27,18,9,0]，392/66/30/8/12/6 modes，各自 λ=max spectral covariance / marginal variance，再精确 scalar Gaussian outer zero mode。离散 cell supremum 上界、Gaussian midpoint remainder、正 fixed-point rounding、NTT/CRT exact convolution 均复用原实现；每六层×5 independent integer dot checks。最后对 p 次根使用 mpmath iv。输出 JSON 的历史字段 second_upper 在 p>2 表示 p-th raw weight moment upper（不代表 second moment）。

|p|严格 ||D||p 上界|参考c|步长|外区间/逐壳 margin|
|---|---:|---:|---:|---|
|2|1.743720000000|1.8|.001|原±8 / 7σ|
|3|2.200418316719|1.2|.001|±8 / 7σ|
|4|2.998232766573|.8|.002|±24 / 15σ|
|6|6.269708107235|.8|.002|±24 / 15σ|
|8|14.025948470200|.8|.002|±24 / 15σ|

p4/6/8 首轮±8证书严格但过松（97.45/2323.89/11587.35），明确保留于 DENSITY_P{4,6,8}_1000.json。问题是 common global normalization 的剔除尾上界相对实际积分过大；因此新证书只加宽有限积分区并按15σ价格支付尾，未调物理或用数据。参考质量 c 的选择仅是粗 deterministic Gaussian quadrature scan（P_SCAN.log，不当证书），其后所有 bound 单独 directed 验证。

对任意 residual R，Hölder + Riesz log convexity：
```
||R||_{L2(μ)} ≤ sqrt(||D||p) ||R||_{L^{2p/(p−1)}(ν)}
               ≤ sqrt(||D||p) ||R||_{2,ν}^{1−2/p} ||R||_{4,ν}^{2/p}.
```
详见 INTERPOLATION.json 对三对 full actual b 的 bound，仍不能认为门通过。

## 另一路精确 vector C

c_vector.py 使用 exact rational ideal rates K+a、原 frozen S，构建 b=C·R 的 Fourier vector coefficients（full 24 unique camera triples），对每项 symbolically 检验 divergence_{ν_a} C=0，每个 pair 42 vector modes。物理 real Fourier metric 下 ||C||²=Σ_k C_k C_-k；该多项式在 exact rational normal ordering 后获得 Eν||C||²=6.07495957/8.61519721/10.18651768，Eν||C||⁴=258.17259308/352.97503559/360.87414441。对理想 exact rate，b=div_μ C，故 ||b||_{H−1(μ)}≤(Eμ||C||²)^(1/2)，严谨 density transfer给5.29318/5.72368/5.75544。实际 native binary rate K+a 四舍五入造成极小差别，不在这条 exact rational identity 内；原 b polynomial 两者的 Gaussian L2/L4 报告已用 actual frozen rate。这条是 H−1 而不是 Gibbs L2 bound，不能直接替代原 gate 所需 norm。 
