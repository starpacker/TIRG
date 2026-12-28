# 真主动四次场全部固定矩、条件运输的实际低方向交叉费用

独立审核 tirg_active_conditional_force_transport/REPORT_ZH.md 与 tirg_actual_uniform_conditional_transport/REPORT_ZH.md。原 M1 固定物理归一化，ψ=X/√R, V=R³, K'=K/R², generator L=V^-1 Δ+b·∇. 保留原球 cutoff、参数、相机、h=.004。假设前报告明确的物理系数 ũ≥u0>0，|r̃|,|g̃|,|H̃| uniformly bounded，N/V=O(1)。不能把这些条件自动移植到独立校准的未知跨尺度参数。以下只做数学，没有新采样。

## 1. 审核

被动 safe conditional ν_x 的 Hessian ≥c>0，transport W_i=∇_H(-L_H^ν)^-1(F_i−ν_x F_i)；真实主动条件 ρ_x=h_xν_x。分部积分 Eρ[(F_i−νF_i)g]=V^-1 Eρ[W_i·∇g+gW_i·G_H] 正确，取 g=1 后得到 V Covρ(F_i,g)=Eρ W_i·∇g+Covρ(g,W_i·G_H)。因此 Δ_i=G_i−W_i·G_H 与真实 transported derivative 的正负号均正确。Q_s L_s q paired r 的 low force fluctuation 改写正确，不能将其余 covariance 视为已小。

Witten pointwise 估计：A=U_HH≥cI，b_v=U_HL v。quartic full Hessian nonnegative，high quadratic positive 加强 A，故 b_v^T A^-1 b_v≤(ũ/2)∫ψ² E_v²。2W·b_v−2W·AW≤−c|W|²+b_v^T A^-1 b_v，从而 (-L_H^ν+c)|W|²≤(ũ/2)||E_v||∞² Z。clamped conditional strong-convex drift gives E|Y_t−y_*|²≤e^-2ct|y−y_*|²+N_H/(Vc)，而 U(x,y_*)≤U(x,0) 给 |y_*|²≤ũQ4(x)/(12c)。所以 |W_v|²≤C||E_v||∞²(1+Z+Q4(x))，没有从 passive ν 偷换实际 ρ_s。finite-R polynomial growth/已有 quartic tails 支付所需积分 domain。

取 L 为原球内 cube |k_i|≤aR，H complement，若球外 safe gap 条件适用于 |k|>aR，那么 H safe。此 L/H 是 exact 证明内部条件化的数学选择，不更改原球 modes 或相机。须包含固定相机模，且 aR 足够覆盖固定摄像模；若欲同已有预注册 H 比较，不能悄然将 H 换掉。应用一维 Hilbert transform real/imag Parseval 的 L4 bound 1+√2 并逐坐标 interval projection，该 rectangular P_L 有 uniform L4 bound；输入 ψ 已 retained，故不需 sharp spherical multiplier 的 uniform L4。所有原 L/H 结论须在同一选定分割内使用。

## 2. 实际非凸全场 Q4 的全部固定矩

Z=∫ψ²，Q4=P=∫ψ⁴，normalized torus volume 1。Z≤√P。主动 L 在双方驱动符号下皆有
 LZ ≤ C−a P,
a>0 independent R. 这是径向 Itô 后 Young 吸收低次项；active |∫ψ|∇'ψ|²|≤C P^{3/4}，因为 smooth band-extension Bernstein uniform L4（不是 sharp ball multiplier）。

另有真实 L P≤C(1+P+Z)。逐项核验：
* kinetic: −4∫ψ³ K'ψ=−12∫ψ²|∇'ψ|²≤0，∇' 含原 K' 对应常数，积分 by parts；
* mass: −4r̃P≤4|r̃|P；
* quartic: −(2ũ/3)||P_ret ψ³||₂²；active 4 g̃〈P_ret ψ³,P_ret|∇'ψ|²〉，Young 吸收一半 quartic，剩 C||∇'ψ||₄⁴≤C P。若 gradients 的 convention 不同，只有 bounded constants 改变；
* conjugate field: 4H̃∫ψ³≤C(1+P)；
* Itô: V^-1 ΔP=(12N/V) Z，因为实正交 Fourier basis 完整 conjugate pair 的 sum e_i²=N pointwise。
实际 ∇P=4P_ret ψ³，||∇P||²≤16||ψ||∞²P≤16N Z P，∇Z·∇P=8P。这里 ||ψ||∞²≤N Z 来自正交 projection diagonal sum。

对整数 m≥2 取真实平稳 polynomial test ZP^{m−1}。product rule 给
 L(ZP^{m−1}) = P^{m−1}LZ
 + Z(m−1)P^{m−2} LP
 + V^-1 Z(m−1)(m−2)P^{m−3}||∇P||²
 + (2/V)(m−1)P^{m−2}∇Z·∇P
 ≤ −a P^m + C_m(1+P^{m−1/2}).
说明：diff term≤16(N/V)(m−1)(m−2) Z² P^{m−2}≤C_m P^{m−1}，cross term=(16/V)(m−1)P^{m−1}；LP term Z times P^{m−2}(1+P+Z)≤C_m(1+P^{m−1/2}). 每个有限 R 的真实 quartic tails 先合法支付所有 polynomial integrals 与 cutoff boundary，再利用 stationarity 和 Young 得 E P^m≤C'_m uniform R。m=1 由 LZ 即得。±实际平稳分布都受同一 bounds，故 ρ_s 亦然（不需要 ρ_s 是某个简单 Gibbs）。

于是矩形 low x=P_Lψ 的 E Q4(x)^m≤C4^{4m} E Q4(ψ)^m，以及 pointwise W 比较，给任何 p≥1，
 ||W_v||_{L^{2p}(ρ_s)}≤C_p V0,
只要 v(x) 在固定有限方向 span 且 ||v(x)||≤V0（固定有限相机 real Fourier basis 令 ||E_v||∞≤√(2d0)V0）。这比首矩结果强化到全部固定矩，非对 p→∞ 的 uniform 常数。

## 3. 实际 paired score residual 的有限方向弱衰减

令 r=Q_s r 为实际 high-centered test，|r|≤M。用 Hölder 配合前节 result，
 ||r W_v||₂ ≤ ||W_v||_{2p} ||r||_{2p/(p−1)}
 ≤ C_p V0 M^{1/p} ||r||₂^{1−1/p}  (p>1).
故
 |E r W_v·G_H|≤ C_p V0 M^{1/p} ||r||₂^{1−1/p} ||G_H||₂,
 |E r v·G_L|≤ V0 ||r||₂ ||G_L||₂.
不需要额外 G 高矩或 E W²G_H² 的可积 uniform upper。相比对全部 ||r||∞ 收费，实际 weak Q 小量产生接近一阶的衰减；常数 C_p 非 uniform in p。对 r=Q_s P_t f 或 Q_s(dP_t f) 的实际 full Markov semigroup reached bounded f，可用已有 actual weak Q gap/temporal energy 直接定价 r 的 integrated norms。不可假设 Q-compressed semigroup preserves sup。
工程坐标 X=√Rψ 中 W 的数值不变（高、低同时缩放），G_X=R^-1/2 G_ψ，D_X=1；原文的 D_eng=R²/V 是 ψ 坐标，低 v 与高 gradient 按各自链式因子代入。不能混用同一式的两种 normalization。

这个结果可支付 paired R* 的 -D E rΔ·v 项的固定相机部分；另一个梯度 E∇_H r·W_v 仍需实际 energy。对 v=∇_x P_s(df) 的全低支撑或 unbounded v，没有证明有限方向 reduction。即使 p 很大，单凭 G_H L2 无法推出 weighted E W²G_H² 小，也未支付实际 reachable full Q gap、Jp normalized scales、P/Q feedback。不是 Gate D PASS 或新物理 experiment。
