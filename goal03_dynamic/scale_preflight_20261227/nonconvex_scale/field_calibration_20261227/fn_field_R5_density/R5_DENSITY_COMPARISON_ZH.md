# R5 calibrated even passive Gibbs：全局严格 Gaussian 密度 L2 比较

结论（保持原 R5 finite Fourier model，非原始离散 MH 的 R3/B 局部证明）：精确旧 proposal mass a=2.9078145815721927, r=−1.9815948315247183, u=5/3，source Gaussian ν_a precision K+a，K=9|k|²，515 modes（|k|≤5）。对于实际无外场偶对称 passive Gibbs μ，

 **||dμ/dν_a||₂≤1.7437191472646407，CV≤1.42848047397832。**

若参数按实际 IEEE binary64 数值而不是上述十进制有理定义，独立单调性与 determinant/normalizer directed 重算给严格 **L2≤1.7437191472646414、CV≤1.4284804739783208**。可用安全向上值1.74372。没有新的物理数据或研究目标更换；不推断主动稳态 θ、跨尺度 Gate D、原始 MH 端点通过。

## 原始 Gaussian Taylor 方案：精确负结果
μ∝exp(−.5 Σ(K+r)|x|²−u avg φ⁴/24)。相对 ν_a 的未归一权重 w_a。对 moment order p，将积分改写到任意 ν_c：
 Eνa w_a^p = sqrt(det(K+a)/det(K+c)) Eνc exp(A avg φ²−U avg φ⁴/24),
 A=(c+(p−1)a−p r)/2, U=p u。
m=Σ(K+c)^−1，centered L=b avg :φ²:−U/24 avg :φ⁴:, b=A−U m/4, d=A m−U m²/8。沿用原 exact Wick 二三阶矩，L≤6 max(A,0)^2/U−d。R5 低模非凸参数使该全局 centered max 很大；二阶 Taylor 在 a=3 的 CV≈2688.74。

第四矩用 13 canonical /93 labelled multigraphs，无自边、每顶点 degree2或4、Wick multiplicity ∏d_i!/∏n_ij!。21³ Fourier grid 精确连续 quartic network 积分：每顶点最多4条频率≤5的边，mode sum 坐标绝对值≤20，无 alias。各 s_i有理通分 D，graph numerator 是非负频率 assignment 之和，≤(Σ integer s_i)^#edges。缺边积分用两次卷积；完整 K4 只有额外 perfect matching，286个 signed-permutation lag orbit exact。21³ separable modular DFT，每长度21的乘加用128-bit unsigned（p<2^61，21 p²<2^127），CRT modulus超过整数界、另独立模数校验，所有 exact second-mode chi-square fourth identity 通过。10个 coarse ref c=1.5,1.8,2,2.3,2.5,2.9,3,3.2,3.5,4；每 ref 参考精度独立对称 Fraction assert；最多29个 reconstruction primes。三组低秩 isotropic integer toy 完整网络 direct meet-in-middle 39/39。该数学计算仅用于积分证明，不是物理实验。

第四 Taylor 用固定有理 shift 搜索，κ4(q)=(e^q−1−q−q²/2−q³/6)/q⁴，单调 Taylor integral remainder，iv directed arithmetic。actual proposal a≈2.9078 的最紧已测 CV仍1049.425，L4=245.0914 at chosen reference；证明全局 max 方案过松，不能用于 bbar residual。保留 R5_TAYLOR4.json。
Z normalizer 下界采用同旧 exact third Taylor at c=3，无自由拟合，a exact proposal 下界1414.7404100656765。较细参考 c3.2 可稍增，但未在主结果中更换。

## 新方法：sequential-shell Gaussian Brascamp-Lieb
对有限 Gaussian 实向量 ξ=(ξ_i) covariance C，C_ii=v_i>0，若 C≼diag(p_i v_i)，则对非负 f_i 有
 E∏f_i(ξ_i) ≤ ∏(E f_i(ξ_i)^p_i)^(1/p_i)。
热流直接证明：u_i(t,x)=[P_{(1−t)v_i} f_i^{p_i}(x)]^(1/p_i)，沿 √t ξ 积分 ∏u_i；导数为 .5 E(∏u_i bᵀ[C−diag(p_i v_i)]b)≤0，b_i=∂ log u_i。t=0给边界独立L^p product，t=1是 joint expectation；对于非严格正/degenerate covariance 可取正光滑近似与 bounded dominated limit。实际函数 bounded above、非负、光滑。

原 Fourier field 按 disjoint K shell 独立 Gaussian groups 拆分。固定其它 groups；21³ grid 上当前 field group ψ(r) marginal variance m=Σ_group s，协方差 matrix 最大 eigenvalue=21³*smax（unitary Fourier），取共同 p=21³*smax/m≥1。令 λ=smax/m，则对任何现场 shift z(r) 有
 E_group exp(avg g(z+ψ)) ≤ exp(avg [(1/λ) log E_{ξ∼N(0,m)} exp(λ g(z+ξ))]).
因此可递归地依次积分高频→低频各 shell，每次只做一维 Gaussian convolution，再把零模精确独立一维积分。这里不是替换高模 joint 为 iid，而是高模 covariance Loewner inequality 的严格上界。初始 g(z)=A z²−U z⁴/24（p=2 时 U=2u），全局上界 Gmax=A²/(4*(u/12))。每层归一递归 F(z)=g(z)−Gmax≤0，且 transformed F(z)≤0。分组固定 cuts：[81,45,27,18,9,0]，对应392,66,30,8,12,6个非零 modes，最后独立零模（不重复任何模态）。选 rational c=1.8。所有 group variance, λ exact rational。

## 全局 directed 一维积分 + exact fixed-point NTT
- 初始 t cells 取 quartic concave-in-t² 的 exact maximum；指数 exp(λ(Fmax))≤1，用 mpmath.iv 45digits endpoint 向上，binary64 nextafter，再乘2^45向上 ceil integer。真实 ≤1故可 cap 在2^45，非下估。
- 对任意输出 zcell 及输入 tcell，Gaussian cell probability 在两cell中心距离最小处最大，offset j=k 时d=0，非零 d=(|k−j|−1/2)Δ。积分中点 upper remainder Δ³*sup|φ''|/24。因 |(s²−1)e^(−s²/2)|≤1，sup≤Gaussian density(0)/variance，严格可计算。概率 upper亦向上量化。
- 线性 positive convolution exact integer：mod (p<2^{61})、power-of-two NTT padding≥len(A)+len(B)−1，primitive root/inverse exact identities 验证，butterfly modular mul 用128-bit；CRT modulus 超 min(len(A),len(B))*2^90 的 nonnegative convolution coefficient bound；返回每个输出 cell 的 exact sum，不用浮点 FFT。每层五个 selected entries 独立 exact direct integer dot，另 whole small vector fixture所有 entries 通过。两个 grid 上已执行24个 root/inverse组合全部证明通过。代码断言 root^(n/2)=−1 与 modular inverse；先前执行结果对应的模数逐项独立重验证。
- 以 integer convolution /2^90 得 outward cell upper，再加 normalized tail upper，cap≤1，directed log/λ nextafter 向上；下一层使用此全 cell 上界。没有插值曲线当证书。
- 初始 |t|>20: g(t)≤−(u/12)t⁴/2；tail=exp(−λ[(u/12)L^4/2+Gmax])/(λ (u/12)L³)*density_max。后续输入 domain 按每个低 shell ≥7标准差向外扩大，外部 F≤0，则 uniform outer-of-cell 整合 Mills bound≤2 sqrt(m/2π)/gap exp(−gap²/(2m))。每层 normalized tail≤2.61e−12（初始约3.12e−22）。最后 z∈[-8,8]，Gaussian 密度 cell max、positive directed scalar sum；外部 normalized tail≤7.18e−27，再乘 common max factor/determinant。
- 两层 coarse/fine固定网格 Δ=1/200 与1/1000 independent integer exact; 不用数学抽样估计任何 bound。coarse density L2≤2.1924430896827105；fine≤1.7437191472646407，second upper 6,085,644.659178218。单纯条件零模、全部高模一次 BL 更松3.3171988877；分多 shell 消除 uniform spectral penalty，保留全部模态及整体模型。数学 Gauss-Hermite diagnostic limit ~1.6468 只是开发显示，不当作证书。

## Binary audit
物理代码 exact stored binary64: r_bin=-4462154872427011/2251799813685248, u_bin=7505999378950827/4503599627370496, a_bin=6547816333015511/2251799813685248。相对于原 decimal/rational，二阶 moment A_bin≤A_dec 且 u_bin≥5/3，故 scalar quartic integrand pointwise≤原上界，determinant ratio精确 directed调整；normalizer lower 以 binary r,u,a 重算 exact c3 Taylor。BINARY_PARAMETER_AUDIT.json 给 binary L2≤1.7437191472646414、CV≤1.4284804739783208，数值稳定。

对于任何已验证的 Gaussian 残差 F（如 weighted bbar control），Eμ F² ≤1.74372*(Eν_a F⁴)^.5；此处**没有验证具体 bbar Gaussian fourth moment**，仅供后续真实残差证书使用。不能用 QMC 残差 RMS 直接替代所需 Gaussian L4，不自动声称跨尺度Gate D通过。

复现：g++ -O3 -std=c++17 positive_conv.cpp -o positive_conv；python nested_BL.py 1/1000；python binary_parameters_audit.py。原 exact fourth失败 comparator: g++ -O3 -std=c++17 wick4_R5.cpp -o wick4_R5；python wick4_R5.py 1.5 1.8 2.0 2.3 2.5 2.9 3.0 3.2 3.5 4.0；python wick4_R5_toy_audit.py；python r5_taylor4.py。零新物理采集/Git写入。
