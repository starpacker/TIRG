# R5 密度比较进一步严格收紧：重叠 covariance 层 + 二阶正 hat 卷积

**实际冻结被动 R5，严格 ||D||₂≤1.2057274363815595，CV≤0.6736309455801802。** 原6个 disjoint shell group 严格 L2 1.743719、CV1.42848。保持相同 r,u,a、物理 Fourier 支持515及已验证 Z≥1414.740410065675。没有物理新数据或 QMC 估计进入证书。

## Covariance 分解

令非零 K levels 从大到小 K_0>...>K_21，s_j=1/(K_j+c)，s_{−1}=0。对于每个 j 引入相互独立的零均值 Gaussian 子场，协方差频谱为 (s_j−s_{j−1})·1[0<K≤K_j]。逐项正半定，所有 514 非零模式的谱和严格 telescoping 到 (K+c)^−1；零模独立保留。这不是假设原场各半径独立之外的新物理近似。对相邻 j 合并为五组 [0],[1…7],[8…14],[15…17],[18…21]，组 pointwise variance m=Σ Δs_j N_j，最大谱 σmax=ΣΔs_j（低频共享位置可同时达到），BL λ=σmax/m。每层独立条件化后仍适用 Gaussian BL covariance 上界。所有 telescope 等式 exact rational assert。

全22层计算开销较大，保留部分中断日志且不作证书；数值诊断 limiting L2≈1.19716，五组≈1.20544，接近。全部 disjoint K shell 反而更松；最佳2/3/4 disjoint grouping limiting≈1.5425，旧6组1.6468。五组原一阶 cell upper .001 严格1.49492、.0005 严格1.34237；后者 CV=.895516。以上诊断不替代证书。

## 二阶正 hat 上界

BL 第 j 层先 normalize 共同全局上界 G，再定义 h_j(z)=E_{ξ∼N(0,m_j)} g_j(z+ξ)，0<h_j≤1，
g_{j+1}=h_j^{q_j}, q_j=λ_{j+1}/λ_j≥1；最后零模 q=1/λ_last≥1。初层 g_0(z)=exp(−λ_0 U(z²−A/(2U))²)。

1. 初始 g_0'' 的全局上界直接由 λ|f''|g+λ²|f'|²g 及 sup |x|^n exp(−λ U x²)=(n/(2eλU))^{n/2} 给出，故节点 piecewise linear interpolation 上加 ε=MΔ²/8 是严格上界。
2. 任意 0≤g≤1 的 Gaussian convolution h 有 |h''|≤2/m（对 Gaussian 核求导，E[|Z²/m²−1/m|]≤2/m），因此 h 的节点线性上界只需各节点加 ε=Δ²/(4m)。因 q≥1 的凸性，h^q≤相邻两 corrected upper nodes 的 q 次幂之线性插值；先 correction 再 power，避免指数很小时绝对残差污染。
3. 正 hat basis H_j(t)=max(1−|t−jΔ|/Δ,0)。其全空间面积 Δ，二阶矩 Δ³/6，一阶矩0。点 Gaussian 卷积系数 ≤Δ φ_m(kΔ)+Δ³ M_k/12；M_k 可取全局 φ_m(0)/m 或局部 φ_m(max(0,(|k|−1)Δ))·[1/m+((|k|+1)Δ)²/m²] 二者最小上界。对截断端点也用完整 hat 上界（正积分）。核和 node 量化 upward 后 exact NTT/CRT 正卷积；本证书 5×5 独立整数点核验。截断外 Gaussian tail 另付，初层 quartic 外尾同原严格证明，最后零模也用经校正节点凸幂插值与正 hat kernel。所有实数 elementary bounds mpmath iv 45 digits / upward binary64 / exact positive fixed point。
4. 独立 analytic Gaussian quadratic test 对节点上界，以及直接高精度 hat 积分核验（HAT_FIXTURE.json），只是实现验证，不以浮点 quadrature 充当定理。

实际二阶证书 DENSITY_P2_HAT_1000.json，.001 网格、final ±8 与每层7σ margin。仍然 21³ 无 alias 网格用于 quartic exponent 的 BL。已验证严格 p4/6/8 五组一阶宽尾证书分别 1.901671486189/2.305636088013/3.091899101371，显著改善旧 2.998/6.270/14.026。对于 b Gaussian L2、L4 旧上界，高阶 transfer 因此给 p8 true Gibbs RMS≤4.258363/4.410142/4.328624，仍不等于实际 nominal RMS或科学 gate PASS。

二阶正 hat 同一 covariance staircase 在 p4/6/8，宽尾 ±24/15σ、Δ=.002，进一步得到严格 density norms 1.532160859907 / 1.995267486160 / 2.778613830253（DENSITY_P{4,6,8}_HAT_500.json），接近粗确定性极限。这些可替代较松第一阶 bound，不改变模型或 gate。
