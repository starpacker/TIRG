# 实际固定驱动：统一四次场能量矩、驻态 score 矩与隐藏概率流的相机屏蔽

本推导从真实物理有限 UV Galerkin 扩散出发。它将上一轮只适用于条件场和直接 curl 的空间平移 Fisher/Hellinger 界，提升到**真实驻态不可逆概率流 v 本身的高动量后验分量**。不依赖弱驱动展开、主动稳态 log-concavity 或高温 Gaussian。仍不等价于非线性生成元的中间频率谱投影，也不直接证明 θ>0。

## 1. 物理单位与严格前提

用归一化物理体积内积及实 Fourier 正交基。P 为真实固定物理 UV cutoff Λ 的正交投影，K=−Δ，N 为含零模的基数，D 为坐标扩散系数。实际漂移
  b(φ)=−Kφ−rφ−(u/6)Pφ³+gP|∇φ|²+H e0.
其中 u>0 固定，g 为固定物理驱动；随规模 b_len 的物理 r,H 有一致有界上限（校准路线需保持并核对），N=O(b_len^d)，ND≤C，D≤D_max。原零场和新共轭场协议仍独立。真实不变密度 ρ 的驻态当前速度 v=b−D∇logρ。

用固定圆滑 Fourier cutoff η=1 on physical ball Λ 的 periodized Schwartz 核，物理导数 convolution L1 有限且不随盒体积增长，得 ||∇φ||_4≤C_Λ||φ||_4。这里**不假设实际 sharp P 在 L4 一致有界**；仅在 L² 用 P 压缩。

## 2. 四次场能量的统一任意固定阶矩

设 Q=∫φ⁴（归一化体积），w=Pφ³，a²=||w||²，F=P|∇φ|²。∑_i e_i(x)²=N，∇_coords Q=4w，Δ_coords Q=12N||φ||²。真实生成元 L 的精确式：
  LQ=−12∫φ²|∇φ|²−4rQ−(2u/3)a²+4g⟨w,F⟩+4H∫φ³+12DN||φ||².
由 ||F||²≤||∇φ||_4⁴≤C_Λ⁴ Q，
  4|g||w||||F||≤(u/3)a²+(12g²/u)||F||²,
  LQ≤−(u/3)a²+C1 Q+C2 Q^(3/4)+C3 Q^(1/2)
且 Q=⟨φ,w⟩≤Q^(1/4)a，故 a²≥Q^(3/2)。
所有 C_i 与 b_len 无关（只依赖固定物理上界）。

对任意固定整数 m≥1，取 c_m≥max(1,96 D_max(m−1)/u)，V_m=(c_m+Q)^m。链法则
  LV_m=m(c_m+Q)^(m−1)LQ+16 D m(m−1)(c_m+Q)^(m−2)a²
可吸收二阶项并得到
  LV_m≤C_m'−c_m' (c_m+Q)^(m−1) a²
（例如先保留 u/6 的负 a² 系数，再用 a²≥Q^1.5 吸收正项的一半；紧致 Q 区间常数有限且一致）。
用在 V_m 上光滑、凹、递增且大值平坦的截断，stationarity 和 Fatou 得
  sup_b E[(1+Q)^(m−1)||Pφ³||²]<∞，
  sup_b E Q^p<∞ for each fixed p.
这比此前仅 E Q 有界更强。无须先假设所有矩存在；截断 V_m 的导数仅在有界状态范围支持，有限维椭圆驻态可积分。四次被动力和实际驱动均保留。

但 a² 的四次矩可能需付物理 UV 的局域集中成本。对此的通用保守界是：物理整数 cutoff R=O(b_len)。用 d 维 de la Vallée–Poussin 乘积核（每轴 2F_(2R)−F_R，Fejér F_n 的 L1=1,L∞=n，对 |k|≤R 恰重现），L1≤3^d,L∞≤(5R)^d。Hölder 插值得
  ||φ||∞≤3^(3d/4)(5R)^(d/4) Q^(1/4).
于是 a²≤||φ³||²≤||φ||∞² Q≤C b_len^(d/2) Q^1.5，
  E a⁴≤C b_len^(d/2) E[Q^1.5 a²]=O(b_len^(d/2))
（上一步取 m=3）。因此 E||b(φ)||⁴=O(1+b_len^(d/2))；主动 F 的第四矩本身一致有限。没有把 a⁴ 当成已经一致有界。

## 3. 用真实漂移 Jacobian 的适应型 Malliavin 路径构造，控制驻态 score

取固定正物理时长 T（不是临界弛豫时间），真实驻态扩散 X_s。令 h_i(s)=s e_i/T，
  U_s^i=(e_i/T−Db(X_s) h_i(s))/sqrt(2D).
这是适应型控制。由变分方程，Malliavin 方向导数 D_(U^i) X_T=e_i；即使 U 依赖路径，Malliavin divergence 对适应型 U 等于 Itô 积分。因此对光滑紧支撑测试 f，积分分部
  E ∂_i f(X_T)=E[f(X_T) M_i],
  M=(1/sqrt(2D)) ∫_0^T (I/T−(s/T)Db(X_s))^* dW_s.
从驻态密度分部得精确 −∇logρ(X_T)=E[M|X_T]。多项式漂移可用停止/局部化和下述一致积分矩完成对偶；控制的二阶和四阶 Itô 积分有限。没有把此 score 当成实际直接观测量。

物理 Jacobian HS 估计：
- K+rI 的 HS²≤N(Λ²+|r|)²；
- D(Pφ³)H'=3P(φ²H')，HS²≤9N Q；
- D F H'=2P(∇φ·∇H')，HS²≤4NΛ²||∇φ||²≤4NΛ⁴ Q^1/2，
因为完整实 Fourier 基的 ∑|∇e_i(x)|²≤NΛ²。
于是 ||Db||_HS²≤C N(1+Q)。Hilbert 空间 BDG（常数不依赖 N），stationarity 与 Jensen，
  E||D∇logρ||⁴ ≤ D⁴ E||M||⁴
   ≤ C_T D² E(∫_0^T ||I/T−(s/T)Db||_HS² ds)²
   ≤ C_T (DN)² E(1+Q)² = O(1).
关键是不依赖真实密度 Hessian 或被动曲率，且 D 随盒长缩小和 N 增长相消。和上式漂移矩合并，真实当前速度
  E||v||⁴ ≤ 8(E||b||⁴+E||D∇logρ||⁴) = O(1+b_len^(d/2)).
驻态全当前速度二阶矩可另外用原 Hodge 能量界一致控制；这里所得为显式第四矩增长上界。

## 4. 相机直接屏蔽隐藏的真实 v 高动量成分

v 作为物理 Fourier 向量在空间平移下协变（真实漂移和 ρ 同时协变），适用前次 Gaussian Hellinger 引理，取 latent Φ=v(X_t) 而非 φ。Z 为白化 n 帧无噪声相机，Y=Z+G，Q_cam=最大物理相机波矢。得到
  Σ_{|k_s|≥K0} E|E[v_s(X_t)|Y]|²
    ≤ [4 sqrt(d E||v||⁴ E||Z||²)/(1−exp(−1/2))] Q_cam/K0.
若相机低模 k~b_len^-1、每帧白化 SNR 二阶矩一致、n 固定，K0~b_len^-α，
  Σ_|k|≥K0 E|E[v_k|Y]|² = O(b_len^(−1+d/4+α)).
在 d=3 即 O(b_len^(-1/4+α))，对 α<1/4 有严格正幂衰减。此处是**完整真实当前速度的条件高动量分量**，不是只看直接 curl。无需白化信号四阶矩；若 n 随规模增长，代价显式为 sqrt(n)。如果 latent 改用已知主动 F，因为 E||F||⁴ 一致，则更强 O(b_len^(-1+α))。

若独立证明白化四阶矩一致，平移 Fisher 正则式另外给出
  Σ_s |k_s|² E|E[v_s|Y]|² ≤ C Q_cam² sqrt(E||v||⁴ E||Z||⁴)
  = O(b_len^(-2+d/4)) for fixed n.
故高动量当前能量 O(b_len^(-2+d/4+2α))；d=3 时 α<5/8 有衰减。这个强窗不能仅凭二阶 SNR 宣称。

## 5. 真正未解的问题

上式是针对真实物理空间动量（每个相机时刻），其 Hilbert norm 包含所有高模型方向且没有人工逐模数放大。但 nonlinear generator H 的中间谱频率不是物理 Laplacian K；不能把物理高动量尾直接当作中间时间谱的有符号和。相机观测混合的零总动量合成源、v 与历史传播的联合随机方向，以及低动量但中间特征频率的源仍需要约束。此结论补充前次确定性 Fourier 方向界和零总动量同源径向逆矩界，未完成固定驱动 θ>0 或 Gate D。长记录的 sqrt(n) 也不能省略。

合成确定性核验：OU 路径控制的 cov(M,X_T)=1（九组参数）及 Fourier 三阶 cutoff 的四次 Lyapunov 生成元等式，见 JSON。未新增真实物理计算、未开放确认集。
