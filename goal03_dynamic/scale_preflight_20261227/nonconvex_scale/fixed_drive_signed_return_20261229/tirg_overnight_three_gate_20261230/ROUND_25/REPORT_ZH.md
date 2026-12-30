# 夜间并行轮 25：适应性软模可任意依赖高噪声的一阶消失；原电影混合系数的平方界

**Gate D OPEN；没有更改协议、没有新增物理积分。** ROUND24 原本需要小扰动历史确定性、或对高噪声的条件信息足够小。本轮将小扰动升级为可由全部高噪声历史选择的随机软 Fourier 带，严格给出低空间维数代价；但原全低背景仍可能非小。第二、三关得到实际全 Markov 混合率和冻结相机 Hermite 阶数的联合必要界，较旧的 TV 指数强。

## 1. 实际相互作用高态：小软模即便内生选择，也不能单独在一阶支撑临界反馈

原模型原高截断 beta>=.26，tau>=-.234，a=.18 sqrt(3)，均匀低背景 m 有界。高态 y 与实际 homogeneous clamped 平稳高 law 同噪声。空间 Lp 规范为平均体积，V=R^3；ROUND24 已证实际 Gaussian-input 导数 Y=Dy 的算子范数 C/sqrt(V)，以及所有固定局部 Lp 矩一致有界。以下 D_noise 与物理空间 D 区分。

令 f(t) 为任意随机实低 Fourier 历史，属于固定零空间均值的 d_R 维空间 F_R（频率低于高截断），对每条历史 sup(||f||∞+||Df||∞)≤C。允许 f 依赖全部高 Brownian，甚至未来，以下只是同一确定性噪声输入的路径比较，绝不声称这种选择定义新的适应性物理随机积分。取原真实高映射在 m+epsilon f 的 pullback 路径 y^eps，考察结尾单位物理时间的平均零模力 B=a∫|DX|²−tau∫X−∫X³/18。以 X=m+y 为基线，delta=y^eps−y。

### A. 无需对随机所选 f 的高方向导数做 Lp 一致上界：直接 secant 能量和伴随余项

在有限窗口 [-T,1]，原共同高 metric 的同-complement 收缩和有界 f forcing 给出 E||delta(-T)||²≤C epsilon²（pullback，任意选择 f；forcing 以 homogeneous X 评价，固定局部矩有界）。同一有限时间 Euclidean retained-quartic differential form，沿高态 secant 积分，对 delta 的立方差保留 c∫delta⁴：
  <delta,b(X+epsilon f+delta)−b(X+epsilon f)> ≤ C||delta||²−c||delta||₄⁴.
证明是 ROUND24 的实际全 Euclidean <u,Db(Z)u>≤C||u||²−c||Zu||²，沿 Z=X+epsilon f+s delta 积分；∫_0^1|(X+epsilon f+s delta)delta|² ds≥|delta|⁴/12。剩余 forcing X→X+epsilon f 的 L² 由 C|epsilon|(1+||X||₄²+||DX||₂) 控制，每条路径同一估计。Gronwall 得
  E sup[-T,1]||delta||² + E∫||delta||₄⁴ ≤ C_T epsilon².
所以 g=delta+epsilon f 在概率×时间×空间的 L2=O_T(epsilon)，L4=O_T(sqrt(epsilon))；插值 Lr=O_T(|epsilon|^{2/r})，2≤r≤4。带限空间导数 D 在固定 r 上由光滑延拓 multiplier 有界（没有使用锐球 projection 的 Lp 有界性）。

实际高伴随 w 从终点 1 的零值回传：
  −∂_t w=A_H(t)^* w+1_{[0,1]} P_H ∇B(X_t), A_H=P_H Db(X_t)P_H.
其所有固定 p 空间—概率矩 O_T(1)。证明复用 ROUND24 Schatten 推导，说明 adjoint 非自伴随项没有被丢掉：有限时间双向欧氏传播保留 ∫||X U^*u||²≤C_T||u||² 及时间反向的对应前向界；微分 w 的噪声导数有 −P_H M_{Xw}Y/3、活性伴随项 −2a P_H D·(w DY)、以及 P_H(2a K Y−X Y/3) 的强制项。对第一项用时间-空间因子分解将 X 留在传播侧；Schatten 乘法 ||M_g P||_Sp≤N^(1/p)||g||p，对第二项用 D 的 L² 算子范数与 Y 的 D_noise op≤C/sqrt(V)，剩余源作相同估计。高 w 的噪声平均为零（空间平移不变，高投影），因此 Gaussian Lp Poincare + Gronwall 给出固定 T 一致局部矩。初/末跳跃指示只需分段积分。

令归一化平均力差 I=∫_0^1 (B(X+g)−B(X))dt。Duhamel 与伴随积分按实际原多项式精确分离：
  I=<w(-T),delta(-T)> + epsilon∫[-T,1]<K_t,f_t>dt + remainder
  K_t=1_[0,1] ∇B(X_t)+Db(X_t)^* w_t .
余项由 w 与 −Xg²/6−g³/18+a|Dg|² 的配对、以及 B 本身的二三阶 Taylor 项组成。任取 p>4，对 w、Xw 等使用上述固定 p 矩，选择 g 的 r=2p/(p−1) 或 3p/(p−1)≤4，Hölder 得 E|rem|≤C_T |epsilon|^{2−2/p}=o(epsilon)。这对 f 任意选择成立，不需要对候选的 v_f 作 supremum，也不需要 f 的时间正则性。高收缩给 ∥w(-T)∥L²(Ω;L²)≤C e^(−κ_H T)，因此初始配对期望绝对值≤C|epsilon|e^(−κ_H T)。

### B. 随机线性方向核在 d_R 个低模上的平均能量 O_T(d_R/V)

固定归一化实单个 Fourier e（sup e 及 De 一致有界），定义 K_e(s)=<K_s,e>。由平移等变，E K_e(s)=0（非零 Fourier charge）。进一步有 Var K_e(s)≤C_T/V，以下给出噪声导数验证而非假定独立。

伴随项写成 <w_s,P_H Db(X_s)e>=∫_{max(s,0)}^1 <∇B(X_t),v_t>dt，其中 v_t=U_H(t,s)v_s，v_s=P_H Db(X_s)e。初值的 deterministic mean 被高投影删除；其噪声微分 −P_H(X_s e Y_s)/3+2a P_H De·D Y_s，Schatten 估计与 Gaussian Poincare 给 v_s 所有固定局部 p 矩一致有界。随后 DV 线性方程与 ROUND24 同理（初值导数非零但有同一尺度），故 finite-T v_t 也具有同一矩上界，均匀于 s,e,R。对 K_e 微分后用 w 消去传播内部 D_noise v，剩余项恰为初始冲击 <w_s,D²b(X_s)[Y_s,e]>、积分 <D²B(X_t)[Y_t,v_t]>、<w_t,D²b(X_t)[Y_t,v_t]>，以及直接的 1_[0,1] D²B(X_s)[Y_s,e]。每项是 Y 或 DY 作用在 L² 检验方向的配对；由 Y op≤C/sqrt(V)，检验方向涉及 Xwv、Xv、wDv 等有限局部 p 乘积，故 E||D_noise K_e||²≤C_T/V。Gaussian Poincare 即得所需方差。时间端点采用单侧值，不影响积分。

于是无需 f 与高噪声独立，直接 Cauchy：
  E |∫ <K_t,f_t> dt| ≤ C_T (E∫||P_{F_R}K_t||²dt)^.5 ≤ C_T sqrt(d_R/V).
具体取 F_R 为 |integer mode|≤K_R 的完整非零实带，d_R=O(K_R³)；当 K_R=o(R)，d_R/V→0。

合并实际余项：
  E|I| / |epsilon| ≤ C e^(−κ_HT)+C_T sqrt(d_R/V)+C_T |epsilon|^{1−2/p}.
任意 R→∞、epsilon→0、d_R=o(V)，先固定 T 再 T→∞，得到 **E|I|=o(|epsilon|)**，甚至实际所选 f 与高 Brownian 完全相关！严格比 ROUND24 的 deterministic mean 版本强。这里仅是零模力的单位时间均值；瞬时力以及常数模式 response 不在结论中。

**对原第一关的意义和边界：** 若真实 critical candidate 的 label-dependent hidden source 差可归因于均匀 m 背景上的这种小、窄带、逐路径有界的零均值软历史（epsilon=sqrt(S)，且 q 在固定时间窗口内的漂移如 ROUND22 可忽略），则它不能产生 ROUND16 所需 O(sqrt(S)) 的实际反馈；不再需要为这部分单独支付 conditional high-noise mutual information。真全低背景还含有 extensive thermal/intermediate modes，既可能在 q 标签下系统变化，也可能产生非均匀 response kernel；没有证明它们可归入上述小软历史，不能宣布原零外场不存在临界点。下一项应把核的条件背景谱集中与粗粒低模的随机 Schur work 联系起来。

## 2/3. 原模型五帧实际 KL 的混合平方界（在明确的真实标准化矩条件下）

沿 ROUND19/21 的原冻结相机 latent U_C（d=6/frame），按真实物理幅 ε_R 标准化，使 E exp(c||U_j||²)≤C uniformly R；这是一个待证的实际临界场矩条件，不以 Gaussian closure 或合成数据替代。读出 Y_j=ε_R U_j+G_j，G 原共同白化 Gaussian。δ_R(h)=||P_h−Π||_{L²(actual stationary)→L²}∈[0,1]，h 原 physical .004R²。

给复数 z，原电影 likelihood ratio 相对标准五帧 Gaussian：
  L(z,y)=E∏_{j=0}^4 exp[z y_j·U_j− z²||U_j||²/2].
令 L_ind 为五帧独立同一平稳边际的乘积。对任意 |z|≤r 足够小，逐步将最后一帧与前面分开：由 Markov 条件和 Jensen，
  |E(F_0...F_{j−1} F_j)− E(F_0...F_{j−1}) E F_j|
   ≤ δ_R(h) ||∏_{i<j}F_i||₂ ||F_j||₂.
适用于复数（对共轭作 L² 配对）。再对前段递归，余下边际均值因子。Hölder 对最多5帧积分，利用统一指数二次矩，|F_i|≤exp(r||y_i||||U_i||+r²||U_i||²/2)。因此上式合并为 |L−L_ind|≤C δ_R(h) exp(C' r²||y||²)；r 取得足够小，R 一致 Gaussian L² 界。反向 likelihood 同理，L_ind 在帧反转下不变。L(z) 对 z 在该圆盘内为 Gaussian L² 解析（同一指数矩控制其导数/积分）。令 Δ=L_fwd−L_rev，则 sup_|z|=r ||Δ||₂≤Cδ_R(h)。

实际非零 charge & inversion（不代换概率律）消除一二阶的所有 time-odd Hermite 系数；A 没有三波闭合故其三阶也全消。d_A=4,d_B=3 为最低可能次数。由 Banach-valued Cauchy 不等式/级数，
  ||Δ(ε)||₂ ≤ C δ_R(h) (|ε|/r)^{d_C}, |ε|≤r/2.
实际 Q/φ≥exp(−ε² E||U||²/2)（Jensen、E U=0），D(P||Q)≤∫(P−Q)²/Q，故
  **I_A ≤ C ε_R^8 δ_R(h)^2,  I_B ≤ C ε_R^6 δ_R(h)^2.**
相较 ROUND20 的 δ^γ 与 ROUND21 的 TV/mixing 一次界，本结果对 actual full L² mixing 给出平方指数且保留 detector suppression。可核查：同一证明以 Taylor 首项为 Hermite 张量 b_{d,R}，余项 L²≤Cδ_R(h) ε^{d+1}；若 b_{d,R}≫δ_R(h) ε_R，则 ROUND19/22 的实际小信号 central/tail 比较在真实统一矩下给出首项支配（需 b_{d,R} ε^d 不超多项式小，防止尾误差相对主项失控）。这不是固定 h 实际 b3 非零的证明。

若 true critical ε_R∼R^(−η/2)，I_C∼R^(−θ_C)，必要条件 **θ_C≥d_C η**，且 δ_R(.004R²)≥c R^(−(θ_C−d_Cη)/2)。若同一实际 Markov mixing δ_R(h)=O(R^(−ζ))，则 **θ_C≥d_Cη+2ζ**；反之若实际 full mixing 指数快而 h 固定物理 ∼R²，任何相机非零幂律都要求 clock 足够慢。若 θ_B 的拟议值低于 3η，则统一标准化指数矩/原探测器匹配/拟议指数三者至少有一个错误。仍不可将 θ_A−θ_B 自动解释为 Jp：共同 J² 竞争、有限帧 signed propagation、实际时钟与临界族都未证。

结论：三关并行，但 Gate D OPEN。仅解析实际模型与清楚标记的必要条件；非确认新数据，0 积分。