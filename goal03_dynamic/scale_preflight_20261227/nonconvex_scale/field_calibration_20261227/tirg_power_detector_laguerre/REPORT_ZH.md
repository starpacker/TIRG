# 原 b,c 双模功率单帧的精确条件 Laguerre 矩—分数桥

五帧 h=.004，真实潜在模型、原独立复高斯探测噪声。此推导不改变设备、不模拟新路径。承接实际稳态 λ（奇偶不对称）×θ（现有 current 方向）插值与五帧 normalized conditional filter。在此用 ζ_i=S_i/ν_i 表示潜在归一化功率，避免与插值 λ 混淆；ν_i=E|noise_i|²。固定 history {y}_{<k}，π^- 是真实插值预测分布；π^-_a、π^-_{λθ} 为有符号切向测度/泛函，质量为零。在 θ 或 λ 内点做正则微分，端点另需连续性/可积性。

## 1. 精确探测核、正交矩和反卷积

观测 R_i=|Y_i|²/ν_i 条件于 ζ_i 的密度
 g_{ζ}(r)=e^{-r-ζ}I_0(2√(ζr)), r≥0.
基准 g_0=e^{-r}，标准 Laguerre L_n 以 E_{g0}L_nL_m=δ_nm 正交。由生成函数
 Σ_{n≥0} t^n L_n(r)=(1-t)^{-1} exp[−rt/(1-t)]，
及真实探测 Laplace transform，可得
 E[L_n(R)|ζ]=(-ζ)^n/n!.
因此 T_α(R)=∏ (-ν_i)^{α_i} α_i! L_{α_i}(R_i) 是潜在多模功率单项式 S^α 的**精确无偏见证**，即便潜在分布与历史任意相关。不同帧探测噪声独立。联合产品基 G_0=∏g_0, L_α=∏L_{α_i}。

对任意实际预测切向 π_q^-，q=a 或 λθ，令 ℓ(y)=π^-g_y, z_q=(π_q^- g_y)/ℓ。由分数定义与条件独立，对任意有限矩且可交换微分的 α，
 E[z_q T_α(R)|hist]=π_q^-(S^α).
尤其 α=0 为零。用任意有限非零多指标集合，条件 Gram H=Cov(T|hist)，μ=π_q^- S^α，得到严格方向下界
 E[z_q²|hist] ≥ μ^T H^+ μ，
若 μ 不在 H 的像内则说明所有量有限/score regularity 假设不相容。可使用常数预测误差中心，不需要不受控全场 Fisher。带历史权重 w(hist) 的单项式给整段相同的 martingale witness；原 b,c 功率差或交叉项可选定后不改变实际摄像。

## 2. 反向严格上界：有界探测矩序列，而非全场切向范数

在 G_0 的 Hilbert 空间，g_ζ/G_0 的 Laguerre 系数是 ∏(-ζ_i)^α_i/α_i!；平方和=∏I_0(2ζ_i)。这既验证条件探测核 L²（固定 ζ），也给出真实 signed prediction image 的严格矩展开。如果 π_q^-g/G_0∈L²(G_0) 且交换已证，Parseval:
 ∫ (π_q^-g)^2/G_0 = Σ_{α≠0} (π_q^- ζ^α)^2/(α!)².
当 q 只是分布型切向时，可直接要求右侧平方可和及适当 signed distribution 等式，不假设存在有限全场切向密度；有限 signed measure 且 ∫ ∏I_0(2ζ_i)^{1/2} d|π_q^-|<∞ 是一个充分条件。

真实预测 ℓ/G_0=E_{π^-}[e^{−Σζ_i}∏ I_0(2√ζ_i r_i)]≥c(hist):=E_{π^-}e^{−Σζ_i}>0。
因此
 **E[z_q²|hist] ≤ c(hist)^{-1} Σ_{α≠0} (π_q^- ζ^α)^2/(α!)².**
这是对真实探测**可见功率矩切向**的上界，不涉及不可见相位方向。c(hist) 只依赖真实预测功率的负 Laplace transform；Jensen 给 c≥e^{−EΣζ_i|hist}，但不许由总体平均直接下界每个 history。

若 Q 个低次矩有有号严格估计，剩余尾项必须独立界。比如固定 history 下切向是有限有符号测度、支持 Σζ_i≤B，总变差 τ，则
 Σ_{|α|>N} (π_q^-ζ^α)^2/(α!)² ≤ τ² Σ_{m>N} B^{2m}/(m!)².
证明用 Minkowski/对每个 ζ 的正项平方和，∑_{|α|=m} ζ^{2α}/(α!)²≤(Σζ_i)^{2m}/(m!)²，舍去非负交叉项。对真实 unbounded power，切成紧区与尾区并保留 τ_tail 加权 I0(2ζ) 范数；不能用 Gaussian detector noise 自己推出 uniform latent tail。更紧可对 π_q^- 的 signed cancellations 直接提供高阶 moment tail。若 c^{-1} 与相应矩尾仅次幂增长且源缩放已独立证，则可把真实条件 score 定价转化为可见矩序列定价。

## 3. 五帧 mixed score 应用和科学限制

采用实际 sequential source，q=λ,θ,λθ 三类。初始 even power 帧的所有 λ,θ 一阶及 mixed scores 均为零（stationary parity），hidden odd tangent 仍影响后续。对每帧以实际 history-conditioned predictive moment 表示 s_λ,s_θ,z，对 λ=θ=0，前两者对所有 even 帧严格零；总 mixed score z 的 martingale L² 正好是四个后续帧的可见 signed moment score L² 和。一般有限驱动仍需先前 centered score innovations 与 conditional covariance cross；不能用若干标量静态矩来代替。

若用此上界证 Gate D，具体需要原 h=.004 的真实推前 π^-_{λθ} 在 b,c 功率矩方向的有号估计、真实 c(hist) 逆矩、统一尾部控制与相应一阶 cross。过去 R3 静态、时间奇见证、Jp 标度诊断并不包含数学插值全部 λθ 预测矩；因此本桥不自动支付这些条件。优点是将隐藏全场收费替换为噪声可见功率矩的明确、可复核算子，且在相位完全不可见时没有错误的 phase Fisher 稳定要求。没有新增积分；Gate D 未通过。

## 4. 无 c(hist) 逆矩的第二个精确上界：Poisson–Gamma 中间读出

同一真实探测核有正混合表示
 g_ζ(r)=Σ_{n≥0} e^{−ζ}ζ^n/n! · e^{−r} r^n/n!.
引入纯数学辅助 N_i|S ~ Pois(ζ_i)，R_i|N_i ~ Gamma(N_i+1,1)。这不是新仪器或潜在物理过程，只是核的精确因式分解。条件于原 history 定义
 w_n=π^- [e^{−Σζ_i} ∏ ζ_i^{n_i}/n_i!], 
 δ_{q,n}=π_q^- [e^{−Σζ_i} ∏ ζ_i^{n_i}/n_i!].
则 Σ w_n=1，Σ δ=0（绝对可和/切向合法时）。正核逐项 Cauchy，或者条件期望收缩，严格得到
 **E[z_q²|hist] ≤ Σ_{n:w_n>0} δ_{q,n}²/w_n.**
零 w_n 要求 δ=0，否则上界取∞。这个 alternative 不含 c(hist)^{-1}、不需要高阶 raw moment 及指数正尾，只要求 Poisson-weighted 有界径向矩的条件分数。数学 auxiliary count 的 Fisher 可以比真实 detector score 更大，故不能用其不通过来否定原 score。

若真实**径向预测切向**有密度 t_q=d(π_q^- projected S)/d(π^- projected S)，则
 Σ_{Σn_i>N} δ²/w_n ≤ E_{π^-}[t_q(S)² · P(Pois(Σζ_i)>N)|hist].
这是辅助尾部的独立可付费用；当 Σζ_i≤B，Poisson Chernoff tail 对 N+1>B 为 e^{-B}(e B/(N+1))^{N+1}，对真实空外必须保留径向切向能量权重而不是物理总体尾概率。无需全 latent path Fisher。若切向仅能表示为径向导数泛函，须对各有界 Poisson basis 直接微分，并单独处理小 ζ 边界；不可借用此 t_q 尾界。

于是两个严格上界可竞争：Laguerre 可见矩对有界 SNR 区域有效，Poisson count upper 不需条件负 Laplace 逆矩；另有独立 detector derivative orthogonality bound 用真实投影路径切向 A_i, B_i 避免小功率奇异。取 min 仍严格。下一步就是在原冻结 h=.004 上为这些**同一个实际条件**径向切向和有限 basis 响应定价，而不是在未经授权的新系统上寻找漂亮分数。

## 5. 高 SNR 原协议下的路线取舍：严格参考反例

原 R3 rotated B common b,c Gaussian comparison parameters q_b=20.974,q_c=47.974、noise ν_b=.00043839161449976796,ν_c=.0002236587457687685，给比较潜在 ζ 指数分布均值 μ_b=108.7568193,μ_c=93.1983415。此为原参数的 Gaussian **参考**，不是真相互作用总体。即使在这个完全可解参考，直接全域 Laguerre score 的 Parseval 费用也可能发散：

若 ζ~Exp(mean μ)，则 R~Exp(mean 1+μ)，N~Geometric(mean μ)。改变 μ，精确 observed Fisher I_R=1/(1+μ)^2；count I_N=1/[μ(1+μ)]，比值 1+1/μ≈1.0092 或 1.0107（这单个 mean 方向的参考性质，非通用 count tightness）。可是 ∂_μ E ζ^n/n!=n μ^{n-1}，全域 Laguerre 展开平方和在 μ≥1 发散。这不是物理信息发散，是真实探测分布相对于过窄 unit-Exp 参考的错误尺度。独立双模也有相同问题。真相互作用有限 R 的 quartic tails 也不能自动给有用的 uniform bound。

因此在实际高 SNR 下应优先用 **Poisson–Gamma 正混合**或已核验的**条件投影导数 Laguerre 收缩**；raw moment Parseval 只用于明确紧域/尾部分离及有号低次矩下界。后者虽消除边界奇异，也收取归一化径向切向和权重，不能认作 Gate D。不得浪费积分仅去铺全域高次 moment menu。
