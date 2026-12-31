# G 理论加固 / R138 — 真非临界窗的长波 KL 具有统一幂次上界：不再依赖抽象弱收敛

在冻结 Gate D 裁决之后，本项只加强最有价值的**非临界**中心结论，不重新打开 D 或确认集。以协作 [71e35120d84f6532a58859d7c4478b2e5d8a7732](https://github.com/starpacker/TIRG/commit/71e35120d84f6532a58859d7c4478b2e5d8a7732) 的 LS/moving/WHITE_ZH.md 、R136–137 真实尖球和 Hessian 四迹为输入。下面给出无需局部极限协方差 uniqueness 的 quantitative Gaussianization。固定真实负质量小窗，原驱动、球投影及相机规则，均无任何更改。

## 1. 真物理平稳读数的 covariance 本来就反序对称

在原 F=0 M1 中空间所有平移与整体反演 y→−y 都保持真动力学、噪声和唯一不变律。对任一 stationary lag，实 Fourier k pair 的跨时协方差在平移作用下是与二维旋转 commute 的矩阵，形如 a I+b J；空间反演把 sin 变号而 cos 不变，强制 b=0。不同 frequences（除共轭对）正交，零模标量自身亦 time-even。故任意有限组固定线性相机（同一 spatial rows 在每帧使用）的 lag covariance 矩阵实对称，时滞反号转置不改变它。

因此每个真实有限 R 的任意对称时间网格，**如果构造与真实中心化 latent movie 具有完全相同 covariance 的 Gaussian comparator，则该 comparator 已经严格 time-reversal invariant**。原 M1 本身并不 Gaussian，也不反序可逆；任何实际非零 movie arrow 完全存在于非 Gaussian 高阶路径结构。此处不是假定存在无限体积的协方差极限。

## 2. 真多模转移鞅 bracket 的定量集中

真实固定小负质量窗的 LS/Poincaré 常数体积一致。以原 Gaussian 读出 whiten 的 latent movie 有固定维数 d_tot，固定资源的行量满足 D||a_i||²≤K（R135 实际 passive noise rule）。写每一白化 centered linear readout 为 √V <φ_{j,R},X(t_j)−EX>，其 φ 的范数≤常数；所有 row 的 Fourier 支撑并集大小 m_R，m_R/V→0（例如原冻结三个复模态 m_R=6）。固定有限维 movie 的任意单位方向 θ 可将系数并入源 φ，常数对 θ 一致。

把各观测截取最后 L 单位的真实 transition martingale；真 stationary 能量衰减使先前的 normalized conditional mean remainder 的 L² 范 ≤C e^(−cL)。记这单位方向的真实 scalar movie statistic X_θ=M_θ+E_θ，M 为真正唯一的全程 real continuous martingale terminal value（各末窗可重叠）：
    [M]=2∫ ||Σ_j 1_{I_j}(s) u_{j,s}(X_s)||²ds.
这里 u=∂P_{t_j−s}F_j。协作真实多模 Hessian 第四迹与 R136 的 Gronwall 不等式在 length≤L 下给
    D E tr W^4≤C m_R exp(C L),  W=∂²P_{t_j−s}F_j.
将 m_R 作为 source term，梯度 flow 的确定范数≤C exp(βL)，trace 能量方程源仅为 C m_R exp(C L)，所以 Gronwall 常数确实可取指数于 L，而不需要把此前固定 L 的符号 K_L 假设成未知超指数。Poincaré 应用于 ∇-pairing，
    Var(<u_i,u_j>)≤C exp(C L) D E (||W_i||op²+||W_j||op²)
                  ≤C exp(C L) (m_R/V)^(1/2).
轨道 bracket 的随机变量同一 law；Cauchy 积分有限个窗口长度（L 的多项式可吸入指数）即
    E|[M]−v| ≤ ||[M]−v||₂ ≤C exp(C L) (m_R/V)^(1/4),
    v=E M²=E[M].
真剩余 E_θ 与 M 可相关，但其 L² 指数衰减和 X_θ 的统一 variance 保证 |Var X_θ−v|≤ C e^(−c L)。不需要把 bracket 当成与 M 独立。

## 3. 用真实 Dambis–Dubins–Schwarz 避开指数于 Fourier 频率的误差

对 scalar continuous M，从 Dambis–Dubins–Schwarz 时间换得到 M=B_τ，τ=[M] 为 Brownian time changed filtration 的 stopping time；若必要在 terminal 后补充独立 Brownian。τ 与确定 v=Eτ 的差有
    E|B_τ−B_v|²=E|τ−v|.
这正是 Itô 等距对积分指标 1_{[0,τ]}−1_{[0,v]}，不假设 τ 与 B 独立。由此在同一概率空间把 M 同真正高斯 B_v 比较，得到一维 W₂ 上界 ≤C exp(C L) (m_R/V)^(1/8)。再把 B_v 与具有 Var X_θ 的 Gaussian 按同一标准正态耦合，variance root difference≤sqrt(|v−Var X_θ|)≤C e^(−c L/2)。配合 E_θ，
    W₂(Law X_θ, centered Gaussian with Var X_θ)
       ≤C[exp(C L)(m_R/V)^(1/8)+exp(−c L/2)].
取 L=a log(V/m_R)（固定充分小 a>0），得到对于 δ=m_R/V，而所有单位 θ，
    W₂ ≤C δ^α   (某 α>0，与 R 无关).                (1)
这是 quantitative Cramér–Wold 的一维投影控制，不声称 joint latent multivariate W₂ 等于其最大 slice。没有利用协作局部极限的 covariance uniqueness；真实 covariance 在每个 R 独立匹配。

## 4. 固定 Gaussian sensor 将 (1) 升级为真完整 movie 密度及 KL 速率

令 S_R 为整个真实 whitened latent movie（维数固定），G_R 为同 covariance 的中心 Gaussian。由 (1) 对 θ=ω/||ω|| 使用 characteristic function：
    |E exp(iω·S_R)−E exp(iω·G_R)|≤C||ω|| δ^α.
加原固定白化独立 Gaussian 读出，Fourier inversion 乘 exp(−||ω||²/2) 后可积，故真实 observed density p_R 与 comparator density p^G_R 有一致
    sup_y |p_R(y)−p^G_R(y)|≤C δ^α.
由第 1 节 Gaussian comparator 在反序下严格一致，反向 q_R 同界，因此 sup|p_R−q_R|≤2Cδ^α。这个步骤保留实际 noisy full movie，非 Markov 投影。

真实 LS Herbst + 固定 R135 noise gain 给统一 square-exponential tails。公共标准 Gaussian φ 下由 R119 / Jensen，
    min(p_R,q_R)≥c φ, |log(p_R/q_R)|≤C(1+||y||²).
因此在 ||y||≤R_y=√(α log(1/δ)) 上，|log(p_R/q_R)|≤Cδ^α exp(R_y²/2)=Cδ^(α/2)。补域积分由平方指数尾 ≤C exp(−c R_y²)=C δ^(cα)。合并得
    **I_C(R)≤C (m_R/V)^η,  η>0.**                       (2)
对固定原三个复 IR modes，m_R=6，故 true noisy complete movie KL≤C V^(−η)，即便按正确有限物理时钟取固定物理帧距也成立。不依赖 Gaussian latent 或全场 EPR 等同 projected KL。常数/正指数存在但无可用数值，未证匹配下界、真实主导阶或 A/B quotient。δ 界用于固定数目的观测 row，其每 row 可由逐渐增长模数的低频带组成；不能直接推广到维数随 R 变或连续全量读出。

R132 的原全态真实物理 EPR 率仍至少 2.4×10⁻⁹ V。同一原相互作用非临界 drive window 的 extensive dissipation 与上述幂次观测隐形同时成立。原 R133 工程帧距随 R² 拉长更给指数上界和长采样检测代价；(2) 是另一个与真正独立物理时钟匹配的数学物理机制。对固定错误独立重启 N_δerr≥const V^η，只称下界。该 η 是保证衰减的非临界有限观测 volume upper exponent，不是 ξ 临界 θ，更非两个不同非零普适指数。深固定负质量的真临界族依然不判定。