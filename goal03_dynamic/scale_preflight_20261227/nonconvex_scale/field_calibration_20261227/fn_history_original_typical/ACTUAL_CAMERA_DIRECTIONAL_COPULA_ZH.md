# 原双相机全方向差的条件依赖消元：精确 KL 共同项与有号 copula 费用
2026-12-28。目的：集中在完整五帧真实 A 的所有可能响应方向，而不是预选一条三点/四点矩；兼容原 fixed-drive, same budget, h=.004。以下数学恒等式不改变读头、路径或实验；不作 Markov readout/Gaussian latent 假设。

## 1. 两台真实相机的共有 KL 与唯一差异项
记 a,b,c/d 为每个复模式的整条五帧历史（包括同一实际 Gaussian detector），P_X 为真实正放 movie，Q_X=ΘP_X 为同一稳态倒放。原 cube x↔y permutation 固定 b、互换 c,d；同壳 detector equivariant。P_ab,Q_ab 完全共用；P_{bc},Q_{bc} 与 P_{bd},Q_{bd} 经该映射完全相同。只要原二维平移/立方对称保持，该等价不涉及真实 dynamics 的近似。也适用于各整条模式的独立全局相位 quotient，但后者丢掉 winding 信息，须 separately 算。

对 X=A 或 B，用 t 表示 c/d。定义真实 conditional density ratios relative to own two marginals
 r_X^+(a,t|b)= p_X(a,t|b)/(p(a|b)p(t|b)),
 r_X^−(a,t|b)= q_X(a,t|b)/(q(a|b)q(t|b)).
称为条件依赖比，不是额外物理模型或依赖结构假设。原噪声保证全 movie smooth positive，真实固定-R 二矩使下列 log 绝对可积：各 noisy marginal density 上界为 Gaussian peak，下界由 Jensen exp(−const−const|y|²)；相同结论适用于 quotient 原密度的 pushforward ratio（也可直接用 orbit Jensen 或 conditional chain）。若讨论原 raw KL，以上已足够。

逐点 log factorization
 log(p_X/q_X)=log(p_ab/q_ab)+log(p_bt/q_bt)−log(p_b/q_b)+log(r_X^+/r_X^−).
积分给**完整真实 KL**
 I_X = J_shared + C_X,
 J_shared=I_ab+I_bt−I_b ≥max(I_ab,I_bt)≥0,
 C_X=E_{P_X} log(r_X^+/r_X^−).
因此 **I_A−I_B=C_A−C_B**，不论 latent nonGaussian、任意时间记忆、任意高阶 angular sectors。这是 signed 条件依赖差：共用两条 pair 的所有真实方向信息（含已证 nonzero neutral curvature）全消。不能误称 C_X 非负；三体条件耦合可削弱或加强两 pair 信号的叠加。在原固定 geometry，a 与 c/d 的相对角度不同，C_X 同时容纳 a-third geometry 和 full triple 的条件关联。若三者给 b 条件独立（两时间方向均成立），C_X=0，两 camera 信息严格相等；这不是实际模型假设。

因 Θ 历史倒序逐元作用且 Jacobian 1，r_X^−=r_X^+∘Θ，得到
 C_X=E_{P_X} log r_X^+−E_{Q_X} log r_X^+ = ∫(p_X−q_X) log r_X^+.
这里共同 time-even copula dependence 自动消去；不能用静态总 conditional mutual information 的大小判断 C_X。令 ℓ_X^cop=½(log r^+−log r^−)，M_X=(P_X+Q_X)/2，u_X=(p−q)/(p+q)，H_X=E_M u_X²，则
 C_X=2 E_M[u_X ℓ_X^cop].
这是全电影有号物理传输的一个 scalar，不丢保留 sector 的 radial structure。实际可见 u 由完整 posterior 决定，ℓ^cop 由有方向的三体历史 conditional law 决定，不以 I_A/I_B 回推 p_R。

## 2. 只控制两个共有方向及有向条件耦合即可给完整 A 统一上界
J_shared≥0，I_X≥2H_X（true reversal symmetry log odds）。Cauchy 给
 I_A ≤ J_shared + 2√H_A ||ℓ_A^cop||_(M_A)
       ≤ J_shared + √(2 I_A) ||ℓ_A^cop||_(M_A).
令 q_A=||ℓ_A^cop||₂。严格解 quadratic:
 √I_A ≤ q_A/√2+√(J_shared+q_A²/2).
因此一个无需任何角向/径向 discretization 的充分条件：
   J_shared ≤ (p_R J_R)^2 ξ^{o(1)},
   ||ℓ_A^cop||₂ ≤ |p_R J_R| ξ^{o(1)}
则 I_A ≤ (p_R J_R)^2 ξ^{o(1)}，即**所有 A 响应方向统一上界**。如果可直接有号价格 C_A≤(p_R J_R)^2 ξ^{o(1)}，则更弱，不要求 L² norm 该小。B reverse-parity odd lower 和 independent p_R 仍需各自原物理付款。因为已证真实 finite-box neutral power curvature nonzero，共用 J_shared 不能简单设为零。更重要地，若独立证明其跨尺度衰减慢于 (p_R J_R)^2，则由 I_A≥I_ab 与 I_A≥I_bt 可直接证伪 claimed Jp suppression，不能用 C_A 负值把真实 pair 信息抵消掉。

如只想比 I_A<I_B，准确等价 C_A<C_B；原 R3 条件 IA<IB 已由独立全 KL 证书得到，故在同条件下推论 C_A<C_B。此处不是新数值界，更不是对临界指数的保证。

## 3. 真实 conditional law 的 score/半群接口
对任意固定原 movie y=(a,b,t)，用各方向实际 stationary path law ν_± 和同一 Gaussian detector product K_i(y_i|x_i)。p_X(y)=E_{ν_+} K_a K_b K_t，q analogous；对应 marginals 删除因子。于是
  log r_X^+(a,t|b) = log E_{ν_+|Y_b=b}[K_a K_t]−log E[K_a|b]−log E[K_t|b].
这是实际 conditional cumulant of two detector likelihoods，完全保留 hidden propagation。对 q 同式 ν_−，不把每帧条件独立当成整条 latent Markov。若引入保留真实 direction homotopy 的 path measures，导数是三项 posterior conditional score 的相同有号差（完整减两 pair 加共同 b）；任何只改变一条 pair 的独立响应在该 log contrast 中严格抵消。真实 fixed-drive ± parity 的两源 Duhamel 可用于此 contrast，但必须为各 conditional likelihood 的 denominators、cross-time source overlap 付款；不能直接将未归一的 signed characteristic 除以 p 认定次幂界。上式定位所需实际物理量，而非已证明 q_A 标度。

总结：严格消去原两 camera 所有共有 pair 方向，完整 A 统一上界降为共有 pair 真实方向预算与真实有向条件依赖的相对费用。不依赖选择最强角谱或某四点响应；也没有自动证明三体条件耦合是高阶。独立 p_R、实际 finite-gap 和跨尺度均未证，Gate D NOT PASS。未新增物理积分。
