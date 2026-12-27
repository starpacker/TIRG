# R3–R6 既有静态资料复算：相机白化高阶矩与普通弛豫对真实 signed resolvent 的接口

不增加物理轨迹、不开放确认集、不重新调整 R6。仅取原独立静态 camera shell 归档，每尺度 16 链、每链4000 帧、工程帧距 .004，原真实 detector noise、原 A/B 代表模式与 Fourier 枚举。四份原文件 SHA256 已逐字节核验（代码 EXPECTED），每一 shell 共轭顺序亦精确核验。数据均为新独立共轭场固定静态开发协议，**非原零外场的固定盒 KL 样本**。以下结果为 existing-data diagnostic，有限 burn/步长/链级不确定性未认证；不是新 static pass，更不是 Gate D。

## 1. 白化五帧高阶矩真实诊断

取三个实际复模，每实 coordinate 白化 sqrt(2/noise) Re/Im。令 E5 为五帧每实坐标平均无噪信号能量（时序倒放不改变），列 (mean E5^p)^(1/p)：

| Camera | p | R3 | R4 | R5 | R6 |
|---|---:|---:|---:|---:|---:|
| A | 1 |103.89|105.01|105.97|106.18|
| A | 2 |116.36|117.77|119.14|119.23|
| A | 4 |141.39|144.60|146.12|146.20|
| A | 6 |165.67|175.62|173.38|173.50|
| A | 8 |188.41|213.88|200.12|200.13|
| A |12 |227.61|292.69|247.97|248.56|
| B | 1 |103.38|104.95|105.75|106.44|
| B | 2 |115.65|117.84|118.99|119.48|
| B | 4 |140.43|144.62|146.15|146.58|
| B | 6 |164.53|173.93|173.89|174.69|
| B | 8 |187.00|207.15|201.17|202.67|
| B |12 |225.55|275.17|248.59|252.30|

p=2 对应白化信号第四矩，有限四尺度的 p-root 最大/最小相差 A 2.5%、B 3.3%；p=4 对应第八矩，A 3.4%、B 4.4%。但 R4 的高阶尾有大链间不确定性：A p=8 的原矩 SE/mean 63.2%，p=12 为94.8%；B 为48.8%、87.7%。所以 **实际低阶矩匹配较稳，高阶尾尚不能声称一致有界**。尤其不能由有限四个 b=1..2 的经验矩断言协作方 KL 尾转换所需的所有固定阶矩至多次幂增长。全部 chain SE、最大值、原噪声、模式映射见 JSON。没有根据箭头统计调整任何相机或参数。

## 2. 将普通对称 ACF 直接转为实际 resolvent skew 界

对真实驻态 S_t=P_t 的同一固定采样间距 Δ，实际 B=(1-r)(I-rP_Δ)^−1 为规范化 discrete geometric resolvent（r=e^{-λ Δ}），不是用 OU 替换。P_Δ 是真实非对称 Markov contraction，故 B firmly dissipative：
  ||Bf||²≤Re⟨f,Bf⟩, 同理 B*。
记 S=(B+B*)/2, A=(B−B*)/2, c0=||f||², c1=Re⟨f,Bf⟩, c2=Re⟨f,B²f⟩=||Sf||²−||Af||²。
由 ||Sf||²+||Af||²≤c1 以及 Cauchy，得到无需非线性迁移 ACF 的严格区间
  max(0,c1²/c0−c2) ≤ ||Af||² ≤ (c1−c2)/2.
c1,c2 只用普通 stationary time-symmetric autocovariance C_k=Re⟨f,P_Δ^k f⟩：
  c1=Σ_(k≥0)(1−r)r^k C_k;
  c2=Σ_(k≥0)(k+1)(1−r)²r^k C_k.
截在原保存的150 lag，missing stationary tail 用 |C_k|≤c0、对应精确 geometric 和负二项尾 cap。样本 plug-in 未给严格 confidence，连续 λ resolvent 也未获步长迁移；这只是实际 **discrete** 公式的数值诊断。

同一资料计算 λ τ_eff={1,2,4,8,16,32} 时 R3–R6 的 skew norm 上包（除以 coordinate RMS）几乎重合：
- shell9, λτ=8：.2022–.2047；λτ=32：.0780–.0809。
- shell18, λτ=8：.1879–.1892；λτ=32：.0526–.0545。
- shell45, λτ=8：.1479–.1482；λτ=32：.0138 附近。
这不是观测到 nonzero skew（上界可以很松），而是**真实条件体现在普通 ACF 的保守 skew upper**。它可用于定价实际 linear source 的 forward/reverse residual commutator。为防止 discrete grid aliasing，另须支付实际连续短时模量；不能从此直接说所有真实 middle spectrum 下降。

## 3. 一个更直接、可独立定价的实际低 current 诊断：零时 ACF 曲率

对 actual whitened linear f=φ_p/σ，真实 continuous L=-H+A，
  C_f(t)=Re⟨f,P_t f⟩,
  C'_f(0)=-E_f=-D/σ²,
  **C''_f(0)=||H f||²−||A f||² = D² I_p/σ²−E|v_p|²/σ²**.
这是 exact generator identity ⟨L†f,Lf⟩；有限原物理 UV 多项式域通过真实驻态矩可支付。前文单方向 actual stationary score D I_p≤C，所以 D² I_p/σ²=O(b^-2)。若能独立证明 **真实右二阶曲率** C''_f(0)≥−O(b^-2)，就有 actual white low-current variance E|v_p/σ|²=O(b^-2)。这会显著改善中性 bounded camera-source loops 的真实 L² 上包（由此前 O(b) 改为 O(b^-2)），而不是猜 current 只是外 K 小。这是一条只需普通对称极短时弛豫与实际 score 的可检验路线，不要求先测时间箭头。

现有数据的 first-grid 第二差分 [C(2Δ)−2C(Δ)+C(0)]/C(0) 四尺度均为正：
- shell9 .001991–.002318（各链 mean nominal SE .00012–.00021）；
- shell18 .006185–.006798（SE .00014–.00020）；
- shell45 .030266–.031054（SE .00029–.00041）。
但 **正的有限步差分不能推出零时曲率正**。同一个连续 stationary C(t) 可以在原 cadence 塞入高频 alias，且这些轨迹只有 .004 保存间隔。若 L³ f 定义域及矩有严格 bound，可用
  |[C(2Δ)−2C(Δ)+C(0)]/Δ²−C''(0)|≤2Δ ||f|| ||L³ f||
支付精细差分误差。当前没有足够紧的物理实际 L³ bound，也没有新极短 time data；不将正差分当作 low-current scaling 证书。下一步可先做解析 bound 或另行审批纯时间对称的短 lag static diagnostic，不用时间箭头目标调参数，不重开 R6。

## 4. 判定

本次真正用原始现有 static receipts 而非继续生成通用抽象条件。结果给 actual collaborator 12D residual 增加两个有意义的普通弛豫证据接口，低阶白化矩稳定但最高阶尾仍未认证，低 current 的真实 zero-time curvature 是缺口。没有新增模拟、没有新的时间箭头统计、未修改物理协议、未宣布 θ>0/Gate D。脚本和全部诊断 JSON 一并提交；raw NPZ 已在用户资料库保留，SHA 在结果中可复算。
