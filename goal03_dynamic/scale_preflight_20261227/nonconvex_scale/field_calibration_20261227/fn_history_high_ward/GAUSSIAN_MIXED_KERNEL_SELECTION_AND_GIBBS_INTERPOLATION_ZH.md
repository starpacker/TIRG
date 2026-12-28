# 高梯度二阶 Ward：Gaussian 选择规则和真实 Gibbs 插值

数学-only；继承 `ACTUAL_PASSIVE_HIGH_GRADIENT_SECOND_ORDER_WARD_ZH.md` 的 B=−½ div_μ V、X=Q_c D_T P_c+P_c D_T* Q_c，V 为实二次 J 顶点。此处 Γ 是同一有限 Fourier 截断的正质量独立模式 Gaussian，中心功率 f_i=S_i−ΓS_i（原 normalization 可乘常数）。i,j 是相异非共轭固定 b,c；高集合 T 对反演封闭，排除 0、±i、±j、±i±j。其余模式在低集合。真实 interaction 插值以 r>0 固定、u≥0，不假定负质量临界处可以直接连续外推。

## 精确 Gaussian 核为零

U_i=D_T f_i 为低 Fourier z=∇S_i contracted with C_T，C_T 的每个 pair 总 charge 为 ±i，至少一条 T leg。由 Gaussian 条件独立和 charge 非零，EΓ[U_i|low]=0：若恰一高，其均值0；两高只有相反 charge 才可间接 Wick contraction，而 ±i 非零。并且 U_i 不含 ±j 腿：若 C 的一腿是 ±j，另一腿 ±i∓j 按假设也是低，与至少一高矛盾。

U_i 每项本身 rank3 Wick：C 的两个腿不互配，低 z_{−a} 若与 C 某腿 a 互配则另一腿为0，且 a,0 均非高，违背掩码。因此 U_i 没有 rank1；这个细节即使 2i 在 T 也成立。f_j 是纯 rank2，与 U_i 无 cross contraction。故 f_j U_i 为纯 rank5。Gaussian B=−½ divΓ V 的 Wick rank≤3（非零仅1、3；二次 V 配 Gaussian 线性 score，且 divergence rank1）。得到严格

    <f_j,[B,X] f_i>_Γ = Γ[B(f_j U_i−f_i U_j)]=0.

该规则不依赖 V cubic 系数或 Gaussian 质量数值。另一种 Wick 解释：f_j 的两个腿均须配 B，B 可用的余腿不足以配纯三阶 U_i。任意会把 ±i±j 收进高集合的阈值不满足条件，不能沿用此规则。

Gaussian OU S_t 保持中心功率本征：S_t f_i=e^{-2q_i t} f_i。故对任意 h≥0，

    <f_j,E_h([B,X]) f_i>_Γ
      = ∫₀ʰ e^{-2q_j(h−s)−2q_i s}<f_j,[B,X]f_i>_Γ ds=0.

同理 score-propagation 边界 <f_j,[E_h(B),X]f_i>_Γ 为零：X f_i=U_i 纯 rank3 不含 ±j，S_t U_i 保持每个 Wick word/charge 并且无 ±j；在 E(B) 的 B insertion 一侧是 f_j 的 rank2，另一侧是 U_i 的 rank3，无 mutual contraction，仍 rank5 对 rank≤3 约为零。这里不宣称两个 χ score endpoint 及全部 T2 均消；需单独检查。尤其实际 J² Gaussian b,c 已有非零反例，不受本项零规则冲突。

## 真相互作用 Gibbs 的精确插值

令 W=∫φ⁴/24, μ_t=Z_t^{-1} exp(−U_0−tW), 0≤t≤u，L_t=Δ−∇(U_0+tW)∇。用原观测的 raw centered powers f_i(t)=S_i−μ_t S_i，D_T 不依赖 t，故 U_i=D_T S_i 不依赖 t。P_t^c 为 μ_t 条件低均值（与时间 semigroup 不同），Ū_i(t)=U_i−P_t^cU_i。B_t=−½ div_{μ_t} V=B_0+(t/2)V·∇W。定义

    A_t=f_j(t) Ū_i(t)−f_i(t) Ū_j(t),
    K(t)=μ_t[B_t A_t].

所有多项式矩与条件中心化可在有限 R 正质量域通过 Gaussian domination 和条件微分证明（条件 covariance 可用 Cauchy/total expectation 控制）；也可先局部截断再积分。精确

    f_i′(t)=Cov_{μ_t}(S_i,W),
    Ū_i′(t)=Cov_{μ_t}(U_i,W|low),
    A_t′=f_j′ Ū_i−f_i′ Ū_j+f_j Cov(U_i,W|low)−f_i Cov(U_j,W|low),
    K′(t)=½ μ_t[(V·∇W) A_t]−Cov_{μ_t}(B_t A_t,W)+μ_t[B_t A_t′].

K(0)=0 已证明，故实际 Gibbs kernel K(u)=∫₀ᵘ K′(t)dt，明确由 quartic interaction insertions、条件中心化及真实 power centering 响应共同产生。若功率用 f_i/P_i(t) 归一化，则 K_norm(t)=K(t)/(P_i(t)P_j(t))，额外 derivative 完全由已显示 factor 给出。此处 t 为 interaction interpolation，不是时间，也未新增任何积分样本。

对于 finite-h E_h([B_t,X_t])，还须微分两个 true semigroup legs 及条件 projector：∂_t S_h^{(t)}=−∫₀ʰ S_{h−s}^{(t)} (∇W·∇) S_s^{(t)}ds；正质量 finite R 下可由真实 flow derivatives justify。零 Gaussian endpoint 不意味着实际 fixed h 或临界族 small；完整 derivative 需定价 conditional covariance、interaction insertion 和动态 leakage。固定 u=1、R→∞ 的统一相对界尚未得出。无 Gate D 结论。
