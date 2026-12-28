# Actual A frozen closure：独立 L1 / moment dual 与 full cube orbit nominal 诊断

仅旧六份已授权 unordered physical static snapshots（raw SHA逐个核验），无新物理样本、真实 time-arrow 序列或确认。与原 RMS archive 完全分离。W 永远固定此前 source 选定 A closure f=X_aX_c,h=X_-b²，保持原相机。Full cube average 不是增加相机读出：利用真实 isotropic stationary law 的群不变性对同一系数作数学 orbit average；48 signed permutations 由固定源三模的 stabilizer 与真实部全 conjugate 严格合并为12 distinct orientations。对每个 signed term（包括 rψ）先 full orbit average 再取 absolute，避免以逐方向 abs 毁掉真取消。原 single orientation 也全部保留。

训练：同 R 另一根 fine 样本，冻结权重后评估 held coarse/fine；不挑符号或 held roots。固定 Gaussian Hodge trial φ 和 prior六组 Gaussian Poisson ψ + X0/thermal control menu。LP 使用直接 nonsmoothed mean |odd residual| 目标，或分别 maximize lower/minimize upper on training root 的 population identity finite empirical 版本。Coefficients free，slack variables≥0，HiGHS 数值 LP；没有篡称 exact rational optimization。12/12 L1 optimum，finite LP maximum primal error1.254e−14、solver primal/dual objective discrepancy1.905e−18。16/24 direct LP side declared unbounded，8 finite. 全36 LP statuses 与88 rows preserved。

Fine held single L1 abs residual 比 RMS 每根下降约0.64–13.52%；均不能 nominal 2-chain-SE 排零。Full deterministic cube L1 fine:
R3 root0 net +1.58400e−5, abs9.11266e−6; root1 −1.08718e−6, abs8.67722e−6.
R4 root0 −1.14169e−5, abs1.82008e−5; root1 −8.43442e−5, abs1.59271e−5.
R5 root0 +7.72502e−6, abs2.84913e−5; root1 −8.39812e−6, abs2.83576e−5.
Orbit abs fee 相较 single 下降约2.4–3.2×，仍只 R4 root1 在 nominal 2-SE 下排零，不能由这套有限步/有限 burn 真正证明总体 sign；R5 两根 net 符号相反，真实尺度 matching 不支持。

Direct upper/lower empirical optimization 16 unbounded sides 说明训练 empirical moment vector 与有限菜单的 |d|≤1 constraint 不相容（可能 finite-step + finite sample + high correlated features 误差），不是实际模型违反 stationary PDE。8 finite sides 的 held paired interval:
- R4 root1 single [−4.79676e−4,+1.99252e−4]; cube [−2.19189e−4,+5.39920e−5]，反而比简单 L1 更宽。
- R5 root0 single [+2.88558e−4,−9.47027e−5]; cube [+5.73901e−5,−6.22637e−5]，两种均上下端反序，明确 empirical inconsistency，不是 negative uncertainty，也不是 strict physical contradiction。不得因此选择另一 root 或声称 gate passes。
训练/held 分离使这些失败可见；在真实 population exact stationary feasible moments 下 valid dual lower≤upper。

下一可行稳健版本（只作数学建议，尚未执行）：若独立 verified moment interval |m_i−mhat_i|≤ε_i，则任何 α 的严格 robust bounds 为 α·mhat ± (Σ|α_i|ε_i+E|r−α·T|)，若 residual expectation 本身只知区间，再用上包。该 convex L1 penalty 阻止优化利用 uncertain moments；nominal chain-SE 不是真正 verified ε_i。对 existing empirical数据若测试此式只能是名义 exploratory，不代替 actual finite-R stationary moment certificate。

判决：L1 与 cubic orbit 真实地降低名义 residual，但 true population A signed coefficient 仍未认证。矩不一致必须保留，不把 unbounded optimization 当科学反例或筛根。未新增物理数据，Gate D NOT PASS。
