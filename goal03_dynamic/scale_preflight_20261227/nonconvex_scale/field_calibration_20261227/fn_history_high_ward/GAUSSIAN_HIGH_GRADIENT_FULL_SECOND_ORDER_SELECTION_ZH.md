# Gaussian 对照：高梯度主部的全部明确二阶项排除

数学-only，继承同目录 `GAUSSIAN_MIXED_KERNEL_SELECTION_AND_GIBBS_INTERPOLATION_ZH.md` 及 `ACTUAL_PASSIVE_HIGH_GRADIENT_SECOND_ORDER_WARD_ZH.md`。固定 Fourier Gaussian Γ，正质量 OU L，原 b,c distinct centered raw powers f_i,f_j。高集合 T 不含 0、±i、±j、±i±j；P_c 条件低均值。U_i=D_T f_i 纯 rank3 Wick、无 ±j，且 P_c U_i=0。X=Q_c D_T P_c+P_c D_T* Q_c；S_h=e^{hL}。χ 是真实 Gaussian 被动 J tangent 密度分数，由 Lχ=div_Γ V 解得，Wick rank≤3（rank1或3）。证明不依赖 χ 的具体系数。

## 两个端点精确零

电流 half-density 二阶端点高主部来自 T=−g[L,X]+T_r：

    −g<χ f_j,[S_h,X] f_i>−g<f_j,[S_h,X] χ f_i>.

因为 f_i 是 OU 本征、X f_i=U_i，

    [S_h,X]f_i=(S_h−e^{−λ_i h})U_i,

其仍是纯 rank3、无 ±j 变量（OU 对角传播保留 Wick word）。乘 f_j 后为纯 rank5，与 χ 正交，第一式为零。第二式用 [S_h,X]^* =−[S_h,X]，互换 i,j 同证。这对所有 h、原 .004 当然成立。

加上先前已证的 <f_j,[E_h(B),X]f_i>=0 与 <f_j,E_h([B,X])f_i>=0，整个被识别的 −g[L,X] 主部分解中的四个显式项均严格零，不是小量估计。

## T2 怎样分出同一高主部

若物理 second jet V2 是 gradient（线性物理 J 的 V2=0 包含在内，普通 field/mass compensation 的二阶 drift 也 gradient），half-density K2 的斜部 T2=w·∇−½ v·∇χ，w=V2−∇(η−χ²/2)=∇ψ，div_Γ w=−v·∇χ。故 Lψ=−v·∇χ。真实 v divergence-free。

对于 Gaussian distinct centered powers f,g，L f=−λ_f f, Lg=−λ_g g, ∇f·∇g=0 点态，故 L(fg)=−(λ_f+λ_g)fg。直接弱形式：

    <f,T2 g>=½<∇ψ,f∇g−g∇f>
             =−(λ_f−λ_g)/2 <ψ,fg>
             =−(λ_f−λ_g)/(2(λ_f+λ_g)) <fg,v·∇χ>
             =+(λ_f−λ_g)/(2(λ_f+λ_g)) <χ,T(fg)>.

T=v·∇。这避免 η，且在本配对上线性依赖 T（χ 保持完整真实 score）。从 T 中拆出的 high principal offdiag T0=−g[L_T,X] 对低乘积 f_i f_j 有

    T0(f_i f_j)=−g L_T D_T(f_i f_j)
                =−g L_T(f_j U_i+f_i U_j),

纯 rank5，因而 <χ,T0(f_i f_j)>=0。通过上式定义的该高主部 induced T2 配对为严格零；并且 <f,E_h(T2)g> 是同一矩阵元乘 ∫₀ʰexp(−λ_f(h−s)−λ_g s) ds，因此其 induced high part 也为零。

注意这是用实际 T2 低矩阵元对 T 作线性账本拆分，不宣称 T0 本身是一台 Markov diffusion 或存在单独的 stationary density。完整 χ、完整 v 用于上式；非 gradient V2 须另付其 Hodge projection。此前 −g[L,X] 的交换子账本与 −g[L_T,X] 的实际 high principal 相差 g[L_l,X]，后者仍在 T_r 内，不能宣称其完整动态贡献同样零。

## 哪些 charge contractions 未被排除

Gaussian quadratic v_i has output charge i；v∇f_i 是 neutral cubic，可能带 rank1 trace。在 <χ,T(f_i f_j)>=<χ,f_j(v∇f_i)+f_i(v∇f_j)> 中：

1. 若 v_i 的 pair 含 ±j，另一腿 i∓j，中心 f_j 可作一个 cross contraction，留下 rank3 并与 χ 的 camera-compatible triad 配对。这是被高集合排除条件刻意排除的固定低/intermediate channel。
2. 若 pair 含 i 与0，低 derivative leg 与 pair 腿内部 contraction 后留下 X0 rank1，再乘中心 f_j 成 rank3，可与 χ 的 (0,j,−j) channel 配对；其实际系数可能为零但不是本选择规则的结果，需按 V、χ 实际值计算。两条 pair 腿同时与 ±j 配对要求输出 i=0，不允许；因此对非零 distinct powers 不出现这一路 rank1 cross trace。
3. 高相对低 input 主部之外的 Q_c T Q_c、[L_l,X]、Gaussian Hodge reference 残余及全部实际 μ≠Γ 的 interaction insertion 不由本 proof 零化；二阶非零 finite-h 真实 Gaussian J² fixture 正说明至少部分剩余 terms 有贡献。不能把本证明作为 전체 J² null。

结论：在明确阈值/正 Gaussian OU 下，高梯度主部的四个 Ward 显式边界/commutator 项及其真正物理 T2 induced 低配对全部为零（任意 h）。这比仅 two B commutators 零强，但不延伸到真实 u=1 或临界 R→∞，那里 Wick rank 正交与低 OU 不变性均失效。无需新数值或物理采样，Gate D 未通过。
