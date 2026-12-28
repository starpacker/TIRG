# 固定 h=.004：单个高 pair bubble 的面积项在完整箭头中消去（Gaussian interaction derivative 的局部拓扑）

数学-only，正质量 Gaussian OU 原有限 Fourier Galerkin，真实 J=2PφΔφ 顶点与 quartic interaction 插值。沿用 `ACTUAL_INTERACTION_DERIVATIVE_CUTOFF_NONCANCELLATION_ZH.md`：孤立 conditional mixed kernel K′(0) 有严格 R² 面积 leading term。本文不声称该静态核的 R² 可直接进入真实 F_h，反而给出对应**单高 pair self-energy topology** 在完整 fixed h 真实 stationary response 的消去。只处理一个明确 topology class，不证明全 c2′(0) 或实际 u=1。固定 h、固定低模式，R→∞；无 physical samples。

## 1. 原生成元的高 pair bubble（避免 stationary Ward 各项分配歧义）

L0=Δ−qX·∇, q_p=K_p+r, K_p=9|p|², s_p=q_p^-1。A=V_J·∇, V_{J,a}=−Σ_{p+q=a}(K_p+K_q)X_pX_q，ordered pairs。Quartic tangent D=−∇W·∇。W 的 Gaussian Wick rank2 是纯 diagonal mass tangent，本节只看 W4 的全固定低腿顶点；它仍是 gradient drift。令 F 为一个固定有限低 Fourier 集合（包含 i,j 的可见腿及本 topology 固定的低中间 charge；非零输出 a）。高 pair p+q=a, p,q∈B_R, 至少一在 T={αR≤|p|≤R}; 两腿均 |p|,|q|≳R。使用一个比 α 更小的高划分条件 projector，仅为标记这类 Wick contractions；mask exact 保留。

考察两次 A insertion，第一（在 backward observable operator ordering）作用低 f，产生高 pair，经过时长 t 的 OU，第二次 A 对该高 pair 的一条腿求导，把它替换成低 a 和另一高 −q，与剩余高 q Wick contraction。得到单高-loop、单低-derivative 的 diagonal drift 核：

    M_t^drift f = Σ_{a fixed} κ_a(t) X_a ∂_a S_t^low f,
    κ_a(t)=Σ_{p+q=a,mask} 2(K_p+K_q)
                   [(K_a+K_q)s_q+(K_a+K_p)s_p] exp[−(q_p+q_q)t].

此处 factor2 来自 V_p ordered (a,−q) 与 (−q,a) 两项；p,q 原始 ordered mask 已在 Σ 中。严格可将 S_t^low 写作 S_t^low ∂_a f 而非 ∂_a S_t^low f；两者相差 e^{±q_a t}，q_a 固定，以下 t→0 collapse 的 O(R) 费用不变。若使用实正交坐标，±a 两个共轭项组成相同实对角 drift。q_p+q_q≥cR²，κ_{a,pq} 的振幅≤CR²。因此每个 pair

    ∫₀∞ |κ_{a,pq}|dt ≤ C,
    ∫₀∞ t |κ_{a,pq}|dt ≤ C/R².

仅 O(R³) pairs，故总 mass coefficient O(R³)，一阶 duration moment O(R)。若第二 A 作用的是另一低 derivative 而不是已经产生的高腿，则高 pair 要有两个 Gaussian covariance contractions，核振幅 O(R⁴ s_p s_q)=O(1)，其时间 integral O(R^-2) 每 pair，总 O(R)。这条 noise/diffusion topology 不产生 R²。此处只计这一对高腿，不代替其它 UV topology。

## 2. 真正 stationary finite-h time ordering 与局部 collapse

对原低观测 f,g，F_h=μ_{j,u}[f P_h^{j,u}g−g P_h^{j,u} f]，其 j²u Taylor 系数可以由从 Γ 开始的有限预时间 −T0 到两个固定观察时刻 0,h 的 ordered Duhamel 扩展得到，随后 T0→∞。这是实际 stationary jet（finite R 正质量；与此前 auxiliary stabilizer continuity/gradient B2 arrow-null 的论证兼容）。无需在此展开未知 active stationary χ。Duhamel 共三个 tangent insertions：A,A,D；观察时刻处只乘低 polynomial。限定当前 topology：一对 A 以第1节方式构成 bubble，D 的全部腿保持固定低集合 F，且 Wick contractions 没有其它 high loops。所有其他 finite-dimensional low words/vertices degree 有固定上限；低 OU rates 固定，与 R 无关。

若 bubble 的两次 A 相邻且不跨观察时刻或 D，令其 duration t、collapse 它到一次低事件，取 ∫₀∞ κ_a(t)dt=:m_a。把 S_t^low 替换 I 并将其余低传播长度平移 t，误差由 finite-dimensional low S_t 的 derivative bound ≤C t（可带 e^{-c gap}）。积分高核的一阶 duration moment，故总 O(R)。扩展 duration domain 至 ∞ 多出的条带：靠近下一固定事件或 D 时，其未占用时间长度≤t，亦由同一一阶 moment O(R) 控制。

若 bubble 跨 observation multipler（时刻0），其左端必须在 [−t,0]，时间 measure ≤t，故 O(R)；若 D low insertion 在 bubble 内，其相对时间 measure ≤t，同样 O(R)。这种处理保留固定 h 而不是令 h→0。Stationary prehistory 的各 Taylor integrals 对 T0 一致：在固定有限 low polynomial space 取常数投影 P0 与其正交补，L0 的正质量低谱给 ||S_s(1−P0)||≤e^{-c s}；任一较早 tangent insertion annihilates P0，故每条通向过去无界端的有效间隔有 integrable exponential。观测 multiplier 本身只在两个固定时刻。由此 collapse/strip errors 可用同样 integrable low envelopes，T0→∞ 不增 R 阶。更形式化可逐个 interval 展开 P0+(1−P0)；每个过去的自由时间在右端 tangent 之前，P0 项严格为零，其余有上述指数。所有低维常数依赖固定 h,F,r、有限 degree，不依赖 R。

结论：当前 single-bubble+all-low-D topology 的完整 stationary j²u coefficient，等于用一次低 diagonal drift M_eff=Σ_a m_a X_a∂_a 替代 A bubble、并与 D_low 各插一次的真实低 OU stationary coefficient，加 O(R)。这一步包括 bubble 在 stationary prehistory 及 finite-gap propagator 的所有位置；只留 semigroup 内而删 stationary initial response 会破坏下面的 cancellation。

## 3. 面积主部由 reversible drift 消去

M_eff 是实 diagonal gradient tangent（m_a=m_-a）；D_low 是固定低空间的 quartic Wick gradient tangent。与 L0 加性噪声组成可逆 gradient family：对于固定 R、足够小参数，以适当 conservative stabilizer 保证可积（只需相关 jet，额外纯 gradient 二阶 tangent 不产生箭头）。因此任何 f,g 与任意固定 h 的 stationary antisymmetric movie expectation identically zero；特别 M_eff 与 D_low 的 mixed coefficient 精确零。这不要求 m_i=m_j，也不要求 M_eff 体积部分可吸收入一个 scalar mass。其 R³ volume、R² sharp-cutoff surface（方向依赖）、任何次级 coefficient 均在这条 reversible low self-energy topology 的完整 time-order ledger 中同时取消。

故孤立 K′(0) 的 R² topology 不能直接推出 fixed-h F_h coefficient 的 R²；对该 single high pair self-energy + all-low W4 topology，完整 finite-h upper 是 O(R)（可能更小），且纯 reversible collapse term exact zero。与之前 Gaussian half-density Ward 的 [E_h(B),X] 与 χ endpoint 的 same measure graph O(R) 相容；E_h([B,X]) 的面积项必由其余完整真实 stationary/propagation terms 的组合支付，而非凭一个静态条件核。

## 4. 留下的精确边界

这里并未声称每个半密度 Ward arm 单独抵消，也未覆盖：W4 含高 legs、额外 independent high loops、zero-mode tadpole/场补偿、A 或 W 的其他 charge geometry、actual u=1 的 nonperturbative propagation。该 proof 只针对从上一报告面积 topology 对应的两个 J 高 pair 产生/吸收 + interaction all-low 图。即使当前类 R² 消去，O(R) 绝对上界仍不足以给临界 Jp 主导。Gaussian perturbative derivative 不能交换 u,R 限制。无 Gate D 或 fixed physical drive 结论，无新积分。
