# B 奇见证的有限活动余项：消去偶阶与未知最高稳态响应

**结构桥，不是数值 finite-drive certificate。** 同一已经校准的连续 R3–R5 物理候选，考虑数学插值 ε∈[−1,1]，固定 r,u，active quadratic drift 与 conjugate field 同时乘 ε；ε=1 为各尺度已经冻结候选，ε=0 为严格偶被动参考。若 future 场校准路径并非线性或 r 随 ε 奇变，则需重新核验对称性。此处不新增真实数据或修改原 protocol。

## 1. B 的奇数阶而不是二阶余项

对标量偶被动势，场反演 X↦−X 把 ε 变成 −ε（active quadratic 与恒定 field 同为偶漂移，整体向量反号）；唯一平稳律与时间路径同样推前。独立圆对称 detector noise 不破坏该关系。B 相机中性三元组及径向–闭环见证 W 是整体场反演奇、时间倒放奇。故
  d(−ε) = −d(ε), d(ε)=E_ε W。
任何存在的偶数阶系数严格零。若证明 |d'''(ε)|≤M3 对 |ε|≤1 成立，则 |d(1)−d'(0)|≤M3/6；若只得 d'''(0) 或小 ε 局部展开，不能外推 actual ε=1。此处精确消去二阶余项，而不是默认有限 drive 线性。

## 2. 用端点投影消掉未知最高阶稳态密度

在被动路径 P0，假定所需密度展开在 L² 有效、系数均可积，ρ_ε/μ=Σ ε^n H_n, H0=1。相对同一起始 μ 的动态似然部分由 Girsanov
  G_ε=exp( ε M−ε² Q/2) = Σ ε^n G_n,
M=1/√2∫ β·dW, Q=1/2∫|β|² ds（工程 D=1；β 已包含冻结 g/field 的尺度）。有限时间无奇异性及绝对连续需独立验证，不能从形式 Taylor 自动推出 G_ε 在 L² 的统一解析性。

实际稳态全路径 nth density coefficient
  R_n = H_n(X0)+Z_n,   Z_n=Σ_{j=0}^{n−1} H_j(X0)G_{n−j}。
方向系数 U_n=R_n−R_n∘Θ。由于两方向拥有同一首末稳态边缘，对于每个 n，E0[U_n|X0]=E0[U_n|Xt]=0。这是严格全阶约束，既不要求相机路径 Markov，也不需要知道 H_n。

设 E 是所有 L² endpoint 函数 F(X0)+G(Xt) 的闭包，Π_E 为正交投影，则
  U_n=(I−Π_E)(Z_n−Z_n∘Θ)。
证明：未知 H_n(X0)−H_n(Xt)∈E，而 U_n⊥E。故
  ||U_n||²=||Z_n−Z_n∘Θ||²−||Π_E(Z_n−Z_n∘Θ)||²；
任意 endpoint 试探函数都可提供真实的负平方修正。观测后继续作条件期望，norm 不增。也可以对任意带独立对称观测噪声的有界路径 W，把 W 在扩展 P0 空间投影到 E⊥，直接算 〈W−Π_E W,Z_n−Z_nᵀ〉，完全不需要最高阶 H_n。此恒等式把早期 A 的二阶 endpoint cancellation 推广为真正 B 三阶及任意阶，而不强行做最高阶 stationary Poisson。

特别 n=3：
  Z3=H2 M + H1 (M²−Q)/2 + (M³−3MQ)/6。
因此 B 三阶只需低阶 H1,H2 与三阶动态 chaos，未知 H3 被精确消去；仍必须支付实际有号动态传播、H2 的低阶 stationary Poisson 残差及统一高阶尾部。二阶项由第1节对 W 精确消失。

## 3. 对真实 KL 的含义

沿用第1节 d(ε)=E_+W 且 W 为 time-reversal 奇，则 E_-W=−d(ε)。Jeffreys 对称性及 Cauchy 给
  I(1)=D(P_1^C||P_1^{C,R}) ≥ (2d(1))²/[2 E_{P_1^C} W²]=2d(1)²/E_{P_1^C}W²。
若改用一般非奇测试 P，定义 Δ=E_+P−E_-P，则同式是 I≥Δ²/(E_+P²+E_-P²)。两种约定不能混淆。对弱 derivative 同式除 ε² 再取 liminf；无需把 Pinsker 用在无界多项式。只有统一证明 d'(0) 与实际 d(1) 差足够小，才可把 weak lower 变成有限 drive lower。由于当前 weak 有号 finite gap 余量很小，简单三阶总范数可能仍太宽；目标应是 endpoint-centered **signed** 修正，而不是扩张更多未经认证的局部实验。
