# 实际反向 arm 高阶 Fisher：只用真实正向终点平移，并关闭 gauge 全状态 score 的条件乘积缺口

衔接 1c37e27 的实际正反 Jacobian 平方互补。此前只能控制真实反向 arm 的初值 score 二阶矩；协作方实际 12×12 Fisher 乘积无法用两个无条件 L² 因子相乘。这次用 **正向物理路径的终点 Malliavin 平移 + Gaussian 观测补偿**，得到两种 arm 在真实 stationary law 下任意固定 p 的初值 score 矩界，避免估计 reverse drift 的高阶导数。随后证明实际 gauge 的若干混合项具有时间平均负幂界，明确尚未控制的 current×conditional-hidden-score。未采集新物理数据。

## 1. 完全使用真实正向动力学的 reverse arm score

在真实 stationary X_t，物理扩散 D，观测 Y_j=C_wh X_{t_j}+G_j (标准独立 Gaussian)。反向 arm 在 cut X_T=x 给定过去观测 Y 的 likelihood 正是实际 forward 路径的条件 law；不改变物理 g，不替代实际 reverse ρ。选择确定性 h(t) 在 cut 前物理时间 δ=1 的窗口从 0 到 1，窗口前恒0；若实际 arm 更短，在数学上延拓未观测平稳路径，不增加观测或实验。采用真实正向 b：

\[
u_t=(h'(t)e-h(t)Db(X_t)e)/\sqrt{2D}.
\]
Malliavin 方向恰为 h(t)e。对落在控制窗口内的实际 Gaussian 读出，同时将其噪声方向取 −h(t_j) C_wh e，使观测 Y_j 的总方向精确为零。于是对任意平滑检验 F(X_T,Y)，

\[
E\,\partial_e F(X_T,Y)=E[F M^{end}_e],\quad
M^{end}_e=\int u\,dW-\sum_j h(t_j)(C_{wh}e)\cdot G_j .
\]

正向扩散控制与 Gaussian 噪声平移均是数学积分分部方向，不是实际干预装置。由联合端点密度及条件密度分部，
\[
\boxed{\ell_-(Y|X_T)=\partial_e\log f_-(Y|X_T)
=-E[M^{end}_e|X_T,Y]+E[M^{end}_e|X_T].}
\]
尤其
\[
E|\ell_-|²= E|E[M^{end}_e|X_T,Y]|²-E|E[M^{end}_e|X_T]|²
\le E (M^{end}_e)^2-I_e,
\]
与上次静态二阶界一致，但本式对任意 p≥2 有条件中心化 Jensen 界
\[
\|\ell_-\|_p\le 2\|M^{end}_e\|_p .
\]
**不需实际 reverse Db 的 Lp 界，不存在逆向 stationary Hess score 维数损失。** 同一控制不带观测补偿时给 stationary score s_e=−E[M_W|X_T]。

实际未来 arm 同理从 cut 开始取 h(0)=1，物理时间1内降到0（未观测的数学未来可延拓），与初始切向之差由适应 Brownian 控制补上：
\[
\ell_+=E[\sum_j h(t_j)(C_{wh}e)\cdot G_j-\int u_t\,dW_t\mid X_0,Y].
\]
对 h 已为0 之后任意长的后续电影，控制和噪声补偿均无需延长。于是首次实际观测可任意靠近 cut，甚至正好位于 cut；没有近端 T→0 的 Bismut 奇异成本，无虚拟观测。

## 2. 真正固定 UV 场的全固定阶矩界

物理实低 Fourier 单位方向 e 的 L∞与 ∇e 的 L∞在固定 UV 下均一致有界。真实未 tamed 正向漂移
\[
Db\,e=-(K+r)e-\tfrac u2P(\phi²e)+2gP(\nabla\phi\cdot\nabla e).
\]
由之前实际平稳 Q=∫φ⁴ 的任意固定阶矩及物理固定 cutoff Bernstein，
\[
\|Db\,e\|_{L^p(\rho;\ell²)}\le C_p(1+\|Q^{1/2}\|_p+\|\phi\|_{L^{2p}(\rho;L²)})\le C'_p .
\]
这是**一个真实 Fourier 坐标的整列 Jacobian**，不随总高维模数 N 付费。对固定物理 δ=1 的线性或平滑 h，BDG 与 Minkowski：
\[
\|M_W\|_p\le C_p D^{-1/2}(\|h'\|_2+C'_p\|h\|_2)=O_p(D^{-1/2}).
\]
Gaussian 补偿项 Lp≤C_p√m_δ ||C_wh e||，m_δ 为控制窗口内真实观测数。实际每帧 gap=.004κ²，κ≥1，所以即便全记录长度增长，单位物理窗口 m_δ≤251；每个归一化实低坐标 σ_phys²=σ_eff²/κ，D=κ^-3，||Cwh e||²=O(κ)≤O(D^-1)。由此对所有固定 p，
\[
\boxed{\sup_t \sqrt D\,\|\ell_\pm(t)\|_p\le C_p,\qquad
\sqrt D\,\|s_e\|_p\le C_p.}
\]
令 x 为真正 aux cut 的六个 low coordinates，k(z|x) 为真实隐藏条件分布。t_e=∂_e log k=s_e−∂_e logπ(x)，后者是 E[s_e|x]，故 √D||t_e||_p≤2C_p。实际 balanced arm 的 hidden posterior averages \ell_{e/o}=E[(1 或 Sgn)\ell_Sgn|x,Y] 以及 t_{e/o} 同样有此界。这里 p 固定；不假设任意 p 的常数统一有界。没有把有限尺度数据当成这些定理的证明。

真实 full current 单方向 v_e=b_e−Ds_e 的未归一化任意固定阶矩也一致有界：|b_e|≤C(1+Q^{3/4}+Q^{1/2})，√D s_e 的矩已控制。但 **v_e/√D 的高阶矩不能由此推出**，即使 v_e²=O(D) 的二阶静态判据最终通过。

## 3. 用真实 entropy dissipation 关闭部分条件 Fisher 产品

对一个实际五帧 gap，长度 H（物理），左右 arm 各自传播符号 ±。给定真实 full X_t 的 arm likelihood 是实际 L_± semigroup 推进 q_t，stationary MI 的 de Bruijn 恒等式给
\[
D\int_0^H E_{\rho f_\pm}\|\partial_e\log f_\pm\|²dt
\le I(X_{cut};Y)_{entry}\le\sum_j C_j
\]
C_j 为每帧 Gaussian readout capacity bound，匹配 SNR 使固定五帧常数一致。这里是 full-state score，**不是包含 t_e 的 conditional low cut score**。先对真实隐藏状态条件 Jensen 再对 sign mixture Jensen，\ell_{e/o} 也有此时间积分。实际 auxiliary 共用 x 的联合测度 ν_t=π(x)m_L(y_L|x)m_R(y_R|x) 的各 arm 边缘正是这些静态 cut/arm 边缘；因此在 ν_t 和归一化时间 dt/H 上应用 Holder 合法，不假定给定 x 的二阶矩乘积可拆成两个无条件二阶矩。

令 q>4 固定，
\[
\eta_q=(1/4-1/q)/(1/2-1/q)\uparrow1/2.
\]
由 L² 时间积分和全部固定 q 矩，
\[
\|\sqrt D\,\ell_{e/o}\|_{L^4(dt/H,\nu_t)}\le C_q H^{-\eta_q/2},
\quad \|\sqrt D\,t_{e/o}\|_{L^4(dt/H,\nu_t)}\le C_q.
\]
于是对于真实 gauge \(M=D I\)，上次得到的 A'_e/A'_o 中 full-state score 部分 −D\ell_{e/o}，与对侧实际条件 low cut score S_e/S_o=\ell_{e/o}+t_{e/o} 的交叉项有如下严格的**归一化时间 L²**界：

\[
\|D\ell_L\ell_R\|_{L²(dt/H,\nu)}\le C_q H^{-\eta_q},\qquad
\|D\ell_L t_R\|_{L²(dt/H,\nu)}\le C_q H^{-\eta_q/2}.
\]

反向交换同样成立，包含左右实际传播、任意固定方向、真实 balanced odd/even 投影；不需要先成功静态实验。H∼κ^z 时是明确负幂，而非把原 L² 乘积缺口掩盖为常数。若后续实际证明或严格诊断得到 v_e/√D 的 L⁴ 一致界，则
\[
\| E[v_e|x,Y_L]\,\ell_R\|_{L²(dt/H,\nu)}\le C_q H^{-\eta_q/2}
\]
同样成立。只有 normalized current L² 不够：即使有未归一化全高阶矩，插值会付出 D 的负幂。对 **current×conditional hidden density score**

\[
E[v_e|x,Y_L]\cdot E[t_e|x,Y_R]
\]
即便 normalized current L⁴ 有界也仅得 O(1)，必须使用真实有符号抵消或 hidden conditional transport/谱方向屏蔽。它是现在明确留下的项。注意协作方 Eq.13 仍需要完整**未归一化**时间积分、实际 joint odd cancellation、moving reference 与分母尾部；上述平均负幂不自动意味着 KL 或 θ 的负幂，不能宣布 Gate D。

## 4. 前瞻性静态诊断附加统计（不改变上次冻结实验原始主验收或预算）

5e67ebc 的 R3–R5 固定静态漂移诊断仍待 Jiahe 明确授权。本证明表明，除了主要 B_eff、G_eff、S_eff 外，**复用完全相同的未来 shuffled full-state snaps** 应预先报告每个真实 cos/sin 方向以及三个 frozen shells 的
- \(E[(b_{\rm phys,e}²/D)^m]=E[(B_{\rm snap,eff}/κ²)^m]\), m=1,2,3,4；
- \(E[\|Db_{\rm phys}e\|^{2m}]=E[(G_{\rm snap,eff}/κ⁴)^m]\), m=1,2,3,4；
- 对应 2m-root、chain-level 独立 jackknife 与 paired coarse/fine 差，全部保留，不能依据观测调整参数、门槛或扩大样本。
这是 secondary static reanalysis only，不增加任何模拟调用、snapshots、箭头或 R6；不能用有限 R3–R5 矩诊断声称全临界族 L⁴ scaling 证明。若用户未批准，不进行物理采样。

## 5. 确定性协方差核验

对实际公式的 Gaussian endpoint score compensation 用 72 个解析 stationary scalar OU 参数组合（3 频率×2 D×4 T×3 noise），四个真实观测时刻含 cut endpoint。联合正态协方差求逆给 exact reverse conditional initial FI，和补偿后的 M 方差减 stationary FI 上端比较；全部通过，最大协方差残差 2.18e−11，二阶/四阶中心化界无正违例。解析 OU 只是符号/范数/噪声补偿检验，不是实际 TIRG 数据。原始核验明细另附。

结论：反向任意固定阶 score 与 gauge 的 full-state propagation score × 条件 score 分项不再依赖未证明的逆向 Hessian 高阶矩。重点转向真正 current×hidden conditional score 零总动量源的有符号频谱控制与真实动态归一化。零新物理轨迹，无确认集，Gate D 尚未通过。
