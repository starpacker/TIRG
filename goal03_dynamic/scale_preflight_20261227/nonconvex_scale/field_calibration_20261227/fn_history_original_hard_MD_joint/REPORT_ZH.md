# 原零场 R3：真实典型 D3 内的固定隐藏投影严格同号

**结果：继承原零场 R3 连续稳态密度/真实有限间隔证书全部上游条件，原相机中帧 D3（三个复读数都≤3×原 outward RMS）内，原冻结单一隐藏三角投影的有号配对严格正：C_D>2.65110528536×10⁻⁷。** 不是完整 T_D、不是主导性或 KL 份额，不跨尺度。原 r=u=1,H=0,g=.02,h=.004、123实模、原 detector 均不变；无新物理、无确认、无任何校准分支。

## 1. 精确 D3 gate 的 charge-preserving detector 条件展开

原 a=(1,0,0), e=(0,1,0), b=(1,1,0), c=(1,2,0)，Q=X_eX_b，W_obs*=Y_a barY_b²。以原 archived exact decimal detector variance s_noise=(.0007476619160650642,.00043839161449976796,.0002236587457687685)，参考 latent s_i=1/q_i、V=s_i+s_noise，η=s_i/V，p_i=|Y_i|²/V。D3^- 定义三腿 p≤9，略小于原 outward-rounded RMS D3，最后明确付款阈值 annulus。

对 m=(1,2,0)，硬门 c_n^(m)=n!/(n+m)! ∫_0^9 x^m e^-x L_n^m(x)dx。c0=1−e^-9 Σ_(j≤m)9^j/j!；n≥1 由 Laguerre derivative 恒等式得 c_n=(n!/(n+m)!)9^(m+1)e^-9 L_(n−1)^(m+1)(9)/n。全部 exact rational × e^-9 interval。Detector damping η_i^n。乘 Q 后 b 腿由 p L_n^2=(n+2)L_n^1−(n+1)L_(n+1)^1 合并，令 A_i=c_i^1 η_a^i,C_k=c_k^0η_c^k,B_j=(j+2)c_j^2η_b^j−j c_(j−1)^2η_b^(j−1)。则 gate M_D 的 normalized Fourier normal Laguerre coefficients 是 A_i B_j C_k，raw M 只 (0,0,0):2 和 (0,1,0):−1。尾 Δ=raw−gated。每个词 rank=3+2(i+j+k)，actual charge neutral；完整立方 orbit 长12 iff i=k=0，否则24，由导出每一个低阶 canonical word 逐一 exact 验证。全体 squared Gaussian norm weight s_a² s_b³(i+1)(j+1)/orbit，乘 Δ²；高频 ν=2q_a(i+1)+q_b(2j+1)+2q_c k。转换 physical normal Wick word 系数 s_b (−1)^(i+j+k)Δ/(i!j!k!s_a^i s_b^j s_c^k)，导出逐词 exact 校验两种 norm 相等。原 signed g4 的尾中心仅 rank3，−1.3392905468062943e−7。

## 2. 高阶误差：精确 η damping 与原同一 H^-1 energy

各一维 N=160 exact interval coefficient sums；盒外由 Parseval 的未算系数平方量与 η^{2n} damping，b 腿相邻项用 2(x²+y²) 和 verified geometric monotone envelope。盒外 total norm² upper1.6278793225204835e−9。有限盒中 source high rank> K 用 actual ν 对每条正项做 upward integer division，A,B,C sequences upward grid1e40，orbit 修正 i=k=0 保留。盒外以最小可能 ν=2qa(N+2)+qb 定价；原 energy Σ_|I|≥9 ν_Iρ_I²≤9.5934714584505333。对 K12 高余项 rank≥29，高能量完全合法；严谨 H^-1 pairing radius=3.2255770045996473e−6。独立第二算法 grid1e36、每个 k block 长4用最低 ν 给上价，radius3.2256826718505518e−6，仍可得到同一负符号。K6 对照 radius5.275339264569615e−6。无物理 sampling 或数学随机数。

低阶尾导出 K6/K12 84/455 轨道，最高 rank15/27。量化 Δ 为1e−40有理数，逐项 exact directed norm 总差≤1.21e−43/4.21e−43，最终额外付1e−35（远大于真误差）。直接 Gaussian L2 整尾 radius3.19e−5，单独低尾 original band 与高尾相加、再减旧 M 独立区间仍不够；因此保留同一 signed density 误差球。

## 3. 同一 signed inverse 的 joint source，保留原物理 β

直接将原已冻结 12-control M source 与负的 low-tail K6/K12 rows 合并，不重新拟合实际 sign、不重复消耗原 M 和 tail 的 density ball。joint source 9115 rows，精确 direct signed D′ inverse 全 rank 支持、高 rank>8 的原 L†g4 cross 确实零；超出原 band key 16bytes 的正频率项明确未匹配但仍保留 direct/Gram，所有负频率项必须命中。原 7959 matrix byte SHA bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec、31,855,744记录、norm²、原五列残差/基线 error²=.11938837794141469 完整复现，新增两列 exact integer action、inverse Gram、四方向 support 与第二 no-optimizer replay。所有实际矩阵与前一 dominance 原 9×9 forms 不变，只新建7×7 joint forms。

|source|新 original signed band interval (µ)|高 remainder radius (µ)|结果|
|---|---:|---:|---|
|M−tail_low,K6|[-31.1946625,-4.1381061]|5.2753393|未定号|
|M−tail_low,K12|[-31.5159689,-3.8334488]|3.2255770|严格负|

精确相加 remainder 和 coefficient quantization fee，D3^- M_D∈[−3.474154591801977e−5,−6.078718368055857e−7]。

## 4. 支付原 outward RMS D3 边界的 tiny annulus，真实区域不是改门

原 proof 的 noise upper decimals (.000747662,.000438392,.000223659)，D3^- 到原 D3 的 p 阈差 δ_i=9(V_upper/V_exact−1)=(8.96507e−9,7.21063e−8,1.08603e−7)。联合 latent/obs 比较 Gaussian 下 X_e 独立，E|X_b|²|Y_b=s_b(1−η_b)+η_b²|Y_b|²，故 Eγ|QW|² annulus 以 p_a p_b²/p_b³ 的 exact Gamma union upper；边缘 density ratio L2≤sqrt(1+.1807880010842570)，Cauchy 得 annulus signed fee≤7.765077973181938e−8。由此

**原 D3 M_D∈[−3.481919669775159e−5,−5.302210570737663e−7]。**

第二 k-block directed high replay 给上端 −5.301153898228615e−7，独立同号。原另由 root 独立 exact verified band 已保护 frozen β=ell_h/G∈(−.6,−.25)，不在 gate 内拟合。因 C_D=2βM_D，因而 **C_D∈(2.6511052853688313e−7,4.178303603730191e−5)**（显示十进制近似；正式值为 HARD_D3_PROJECTED_SIGN.json 中完整分数）。这是原 h=.004 的实际固定隐藏通道投影在原真实 noisy typical D3 中的有号分量；Q 仍 latent 数学分解，绝非开放新读头。尚未支付真实中心 conditional total T_D 或 S_D=2C_D−T_D；不能用 C_D 正替代 total 或 KL 下界，更不能宣称 D3 dominance 或跨尺度 Jp。Gate D NOT PASS。
