# 真物理有限驱动 parity 密度的静态矩对偶：不用估计全场 density ratio 即可做有号证书
独立共轭场校准分支，真实相互作用生成元 L=L0+b1·∇，L0=Δ−∇U·∇ 为同 r 的真被动 Gibbs 层，μ0∝e^(−U)，b1 含实际 g 和 H。原 R parity 下 b1 odd；ρ_s=(ρ+ +ρ−)/2, a=ρ_s/μ0, c=(ρ+−ρ−)/(2μ0), d=c/a∈(−1,1)。下面不新增物理采集，不换原相机，冻结 .004 与原确认不动。是 actual finite-R stationary moment 条件，不是把 Gaussian reference 当真实分布。

## 1. 实际 stationary parity 方程生成任意多个可验证线性约束
真实 passive operator A0=−L0, δ_μ=μ^-1 div μ(·)。相加/相减 stationary Fokker–Planck：
 A0(a−1)=−δ_μ0(c b1), A0 c=−δ_μ0(a b1).
对于 R-odd scalar ψ_o 与 R-even scalar ψ_e，真实 ρ_s 的偶矩给出：
 Eρs [d A0 ψ_o]=Eρs[b1·∇ψ_o],
 Eρs [d b1·∇ψ_e]=Eρs[A0 ψ_e].
左边的两个 target functions 均 odd，右边是可由既有无序静态样本估计的 even observables。等式来自 actual stationarity，并经 localization（finite R quartic tail），不是弱驱动展开。独立校准的 physical mean M=Eρs[d X0]、thermal relation 可以并列放入。若用 thermal Poisson trial，必须将 Poisson residual 的 exact even moment 全保留，不能把拟合 trial 称作真实 inverse。

## 2. 最优静态矩对偶的严格上下端
已知 even measure ρ_s（在数学判定中真实），选有限个 odd functions T_i，已知约束 m_i=Eρs[d T_i]。任何 odd 见证 r, 任意实系数 α 有严格
 α·m−Eρs|r−α·T| ≤ Eρs[d r] ≤ α·m+Eρs|r−α·T|.
关键是 |d|≤1 pointwise；无需估算 χ²(ρ±||μ0)，也无需将 unknown high-field density ratio 乘全场 active drift 的巨大范数。所有被积量均是已知偶函数：m_i 由 stationarity 生成，|r−α·T| 为偶；这为静态无序数据提供真正可审计的物理上包、下包。

给定 finite constraint menu，不额外假定 d，其最佳 bound 是在 α 上取 sup lower/inf upper。此对偶在真实可行 m 位于 moment polytope 相对内部时 exact：bounded odd functions d 的可行集合在 L∞ weak-* 紧，其 moment/image convex compact；支撑函数 sup_(|d|≤1, odd) Eρs[d f]=Eρs|f| 对 odd f 由 d=sign f 取得，凸分离给有限维拉格朗日对偶。边界 m 可以用缩小到实际 affine face/极限处理。故如果最优 bound 仍跨零，单靠此有限菜单、|d|≤1 与 even ρ_s，**不能**认证目标的符号；需要加强真实 dynamical/stationary constraints，而非重新选择有利 root。实际 d 通常不饱和、满足更多 PDE，不将极端 d 当作真实 stationary counterexample。

## 3. 真实 A short-gap 系数的适用
对于 A 的 R-even 任意相机向量试场 W (含 Gaussian detector 后将函数 pullback 至 true field)，passive weighted solenoidal projection Π0:
 a V_s=Π0(c b1), a V_a=Π0(a b1).
从 true stationary current flux 与 ∇a=c b1−a V_s、∇c=a b1−a V_a 得来；没有用未知 ρ_s Hodge。于是实际混合 numerator 配对
 <V_s,W>ρs=<d,b1·Π0W>ρs.
对任意 frozen passive scalar φ，rφ=−δ_μ0W−A0φ,
 <V_s,W>ρs=Eρs[d b1·(W−∇φ)]−Eρs rφ,
因为 b1 c 的真实 passive equation 将 hidden projection error 转成 **signed known even moment**。因此取 r=b1·(W−∇φ) 的上面 moment dual，完全保留 −Eρs rφ；T_i 包括 A0 ψ_o、b1·∇ψ_e、X0 与 independently measured thermal matching。仅优化 residual 函数空间，不拟合真实箭头符号。

在 population 上，可由严格包络每个 signed A current coefficient，继而结合已证 projected Gram 下界及 observer Hodge 上界。有限静态样本的名义平均、链 SE 和 coarse/fine 差异不是这种总体证书；训练与 held roots 必须分离。该 dual 不能自动给全 noisy movie KL 上端，亦未证明实际 A mixed Wilson amplitude 随 R 的 uniform scaling。Gate D NOT PASS。
