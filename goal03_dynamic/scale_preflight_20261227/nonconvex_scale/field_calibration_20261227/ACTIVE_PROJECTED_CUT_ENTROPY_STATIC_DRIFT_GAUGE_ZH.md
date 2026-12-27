# 实际低 cut Fisher 的投影熵恒等式：同号 current×hidden-score 精确消去

继 9920f2b 六组真实模型静态诊断完成之后，继续针对协作方 actual Eq.5/8 的条件低 cut score，而非任何旧的 12D integrated-drift proxy。本次发现：**无需分别估计隐藏条件 density score t 与不可逆流 v 的乘积**；利用真实 stationary marginal score，可精确选择正反不同 gauge，完全去掉该大乘积。さらに其真实低 cut likelihood 满足有漂移的投影 Fokker–Planck 方程，可以对全部六个 visible coordinates 建立时间平均 Fisher 界。没有假设低坐标构成 Markov 过程，没有改变相机或物理协议，无新物理数据。

## 1. 真实低边缘 drift–Fisher 正交

物理有限截断，D 为同一实坐标的扩散，b 为真实正向连续漂移，ρ 真平稳，s=∇logρ，v=b−Ds。x 为冻结六个真实低模实坐标，z 其余，π(x)=∫ρ(x,z)dz，s_π=∇logπ。令 m(x)=E[b_L|x]，j(x)=E[v_L|x]。真实低边缘 stationary conservation 是
\[
m=j+D s_\pi,\qquad\delta_\pi j=0 .
\]
因此
\[
\boxed{E_\pi|m|²=D² I_\pi+E_\pi|j|²\le E_\rho|b_L|².}
\]
这也对任意更小的 visible 两模式实边缘成立，无需低坐标 Markov 性。证明：对任意低 x 检验，\int ρ v·∇f(x)=0；用截断 logπ 得到 j 与边缘 score 正交。此前实际 full score L² 及 drift L² 确保截止成立（也可通过 stationary 增益和梯度的闭包表示）。

定义一个由真实静态漂移直接决定的量
\[
\boxed{\beta_\kappa=D^{-1}E_\rho |b_L|².}
\]
对任意 arm (真实传播符号 ε)，B_ε(x,y)=E[b_L|x,y,ε]，R_ε=B_ε-Ds_π。此处 B_ε 是**同一正向 b**的条件预测，不是 b_- 或零外场漂移。由 E[B_ε|x]=m(x)，对实际 \pi(x)\bar f_\epsilon(y|x) 联合测度有 exact
\[
E|R_\epsilon|²=E|B_\epsilon|²-D² I_\pi\le D\beta_\kappa.
\]
比用三角不等式同时支付两项更强。当前已完成 R3/4/5 的有限步独立静态证据，显示单方向 B/D 随 κ 近 κ^-2（工程 B_eff 基本一致），但**尚未严格证明真实全尺度 βκ=O(κ^-2)**。

## 2. 真正的 gauge 重写：符号同 arm 的大 V×V 精确消失

实际 full-state arm likelihood f_ε，\bar f_ε=E[f_ε|x]，条件预测
\(V_\epsilon=E[v_L|x,y],\ T_\epsilon=E[\nabla_x\log k(z|x)|x,y],\ L_\epsilon=E[\nabla_x\log f_\epsilon|x,y]\)，low arm score \(s_\epsilon=T_\epsilon+L_\epsilon\)。物理 D 单位的前述 gauge M=D I 给
\[
\tilde a_\epsilon=-\epsilon V_\epsilon-D L_\epsilon .
\]
真实 identity \(D T_\epsilon=B_\epsilon-V_\epsilon-Ds_\pi=R_\epsilon-V_\epsilon\) 直接得到
\[
\boxed{\tilde a_\epsilon=-\epsilon R_\epsilon+\epsilon D s_\epsilon-(\epsilon+1)D L_\epsilon.}
\]
故 **同一实际传播符号 ε 的左右 arm** 的 scalar antisymmetric cross
\[
K_\epsilon=\tilde a_{\epsilon,f}\cdot s_{\epsilon,g}
-s_{\epsilon,f}\cdot\tilde a_{\epsilon,g}
\]
满足
\[
\boxed{
K_\epsilon=-\epsilon(R_{\epsilon,f}\cdot s_{\epsilon,g}-s_{\epsilon,f}\cdot R_{\epsilon,g})
-(\epsilon+1)D(L_{\epsilon,f}\cdot s_{\epsilon,g}-s_{\epsilon,f}\cdot L_{\epsilon,g}).
}
\]
这个等式包含完整 conditional hidden score，没有近似；消去的 εD s_f·s_g 正是允许的 gauge，不改变实际 Eq.5。换言之反向 gauge 可直接用 \(R_-\)，正向用 \(-R_+-2DL_+\)。这是对实际 drift regression 的特定 exact 重写，不是丢掉隐藏 covariance 或独立相乘无条件 L²。
 
过去最困难的 \(V_f\cdot T_g-T_f\cdot V_g\) 也可单独核对：
\[
= D^{-1}(V_f\cdot B_g-B_f\cdot V_g)-(V_f-V_g)\cdot s_\pi .
\]
原先两个 current 的乘积 \(V_f\cdot V_g\) **逐点精确相消**，剩余的真实正向漂移和边缘 score 正是本批静态诊断及下一节可控制的量。此身份适用于全部6维，不只轨道方向。若不同传播符号混乘则不能直接套同号等式；协作方两个辅助重叠路径各自使用共同符号，满足这里的条件。balanced odd/even 的权重和 moving denominator 仍须在最后按真实 Eq.13 分别保留。

## 3. 投影 Fokker–Planck：直接控制真实 low-cut score 的时间积分

固定一个实际 arm record Y（以及传播符号 ε），移动 cut 向远处延迟真实物理时间 t，令 \(f_{\epsilon,t}=P^\epsilon_t f_{\epsilon,0}\)（后续 frame 结构固定）。其边缘 \(\bar f_{\epsilon,t}\) 一般不是低 Markov semigroup。对任意 u(x)，用实际 stationary adjoint \(L_\epsilon^*=L_{-\epsilon}\)：
\[
\partial_t \int \pi u\bar f_\epsilon=\int\rho f_\epsilon L_{-\epsilon}u
=\int\pi\bar f_\epsilon[D\Delta_x u+\hat b_{-\epsilon}\cdot\nabla_x u]
\]
其中 \(\hat b_{-\epsilon}=E[b_{-\epsilon,L}|x,y]\) 正是协作方真实 opposite-direction drift prediction。故精确的低 cut density PDE 为
\[
\partial_t(\pi\bar f_\epsilon)=D\Delta_x(\pi\bar f_\epsilon)-\operatorname{div}_x(\pi\bar f_\epsilon\hat b_{-\epsilon}),
\quad
\boxed{\partial_t\bar f_\epsilon=-\delta_\pi(\bar f_\epsilon\tilde a_\epsilon).}
\]
因为 \(\tilde a_\epsilon=\hat b_{-\epsilon}-D(s_\pi+s_\epsilon)\)，这就是上节 same gauge 量。此式是 full Markov 路径的投影恒等式，不是假设 x 具有自治动力学。

实际 low-cut MI \(E_\epsilon(t)=I(x_t;Y)\)；由于 stationary p_ε(Y) 不变，
\[
E'_\epsilon(t)=E_{\pi\bar f_\epsilon}[\tilde a_\epsilon\cdot s_\epsilon].
\]
容量上界 0≤E_ε≤C_cam（固定五帧 matched white SNR）。定义 \(\mathcal I_{\epsilon}^{cut}=E|s_\epsilon|²\)。代入 exact gauge：
\[
E'_-=E[R_-\cdot s_-]-D\mathcal I_-^{cut},
\]
\[
E'_+=-E[R_+\cdot s_+]+D\mathcal I_+^{cut}-2D E[L_+\cdot s_+].
\]
第二个式子不能误解为负 diffusion 的物理过程；它只是同一投影正 diffusion 方程把未知 reverse drift 以真实正向 b 与 full arm score 表示后的恒等式。

在每个实际帧间 gap 长 H 上，full-state score 的 earlier true de Bruijn bound \(D\int_0^H E|L_\epsilon|²dt\le C_\mathrm{cam}\)；切口处 Gaussian 观测与此前 full-score moments 处理无奇异点。由 Young 和上节 \(E|R_\epsilon|²≤Dβκ\)，分别有
\[
(D/2)\int_0^H\mathcal I_-^{cut}dt \le C_\mathrm{cam}+H\beta_\kappa/2 ,
\]
\[
(D/2)\int_0^H\mathcal I_+^{cut}dt \le C_\mathrm{cam}+H\beta_\kappa+4 C_\mathrm{cam}.
\]
故对实际 low conditional score（**包括隐藏 conditional-density score，不只是 full-state score**）
\[
\boxed{\frac{D}{H}\int_0^H\mathcal I_-^{cut}dt
\le 2C_\mathrm{cam}/H+\beta_\kappa,\qquad
\frac{D}{H}\int_0^H\mathcal I_+^{cut}dt
\le10C_\mathrm{cam}/H+2\beta_\kappa.}
\]
与先前需要隐藏 mutual information 或反向 Hessian 的路线不同，本式仅用真实正向静态 drift。若后续严格证明 βκ=O(κ^-2) 且物理独立帧距 H∼κ²，则 **sqrt D 乘真实 cut score 的 gap-平均 L² 确实 O(κ^-1)**，包含三个径向及相对 closure-phase，不再只是二维轨道。

在同一个 true auxiliary joint \(\nu_t=\pi(x)\bar f(y_f|x)\bar g(y_g|x)\) 上应用 Cauchy（边缘是上面的实际 arm），左右 arm 共用 gap H 时，K 的归一化时间 L¹满足
\[
\langle|K_-|\rangle_{t,\nu}\le2\sqrt{\beta_\kappa}\sqrt{\beta_\kappa+2C/H},
\]
\[
\langle|K_+|\rangle_{t,\nu}\le
2\sqrt{\beta_\kappa}\sqrt{2\beta_\kappa+10C/H}
+4\sqrt{C/H}\sqrt{2\beta_\kappa+10C/H}.
\]

即 \(O(\beta_\kappa+C/H)\)；若 βκ~κ^-2、H~κ²，整个物理 gap 积分至多 O(1)，终于将原隐藏交叉的大幂降到普通临界时间量级。注意**O(1) 并非正的额外慢化指数**。真实 signed difference、平方根 density、moving reference 和 rare-tail 仍必须进一步使用，不能用归一化时间平均的小量冒充原 Eq.13 未归一化积分。

## 4. 附加结果：条件性完整轨道 ridge 去除

独立于第3节，静态 βκ=O(κ^-2) 会令 physical low marginal Fisher \(I_\pi≤βκ/D\)。白化 pair score Fisher 因 σ_phys²=O(κ^-1) 得 \(I_{\pi,white}≤σ_{\max}² βκ/D=O(1)\)。这正是 9920f2b strongest-pair Hardy 所缺的假设，未假设 Gaussian 边缘。
如果还严格证明 actual \(b_e/\sqrt D\) 的固定8阶矩一致有界（本批同快照8阶诊断支持而非证明），则由之前 stationary score all-p 结果，\(v_e/\sqrt D\) 也 L8 有界。白化 gauge drift A' L8=O(κ^-1)，真实 white cut score L8=O(κ)。对准确轨道 P 与 ridge P_η：
\[
\|((P-P_\eta)A')\cdot s_\xi\|_2
\le\|P-P_\eta\|_4\|A'\|_8\|s_\xi\|_8
\le C\eta^{1/4}.
\]
正则化轨道部分用 \Theta L4=O(κ^1/2) 和 A' L4=O(κ^-1) 得 O(κ^-1/2 η^-1/2)。选择 η=κ^-2/3，**整个真实二维轨道 L² pairing 条件性 O(κ^-1/6)**，包括秩退化稀有区。若白化 signal L4 一致可再改善，但这里未假设。仍不把此瞬时 pairing 认作 Eq.13 全积分。第3节的完整6维低 Fisher 控制是另一互补结果。

## 5. 验证与下一道真实门槛

400 个 same-sign gauge 随机确定性代数对照，最大误差7.99e−15；192 个解析 stationary rotating OU 条件低熵微分对照（含非零旋转与有限 Gaussian 读出），正反 formula 最大误差7.11e−15，边缘 projection 1.11e−16。它们只验证符号、实际时间朝向及 Joined score algebra，不是 TIRG 新样本。R3–R5 已有 static B_eff 与高阶矩趋势进入本理论的明确 βκ 条件，但未变成未经认证的全尺度界。

下一步应直接目标为**实际 K_+ 与 K_- 的有符号差相对上述 O(1) 普通临界预算再变小**，例如利用同一 actual low cut drift R 的正反后验差、conditional low MI 正反差及 A/B closure selection；不要再单独估计大隐藏 t×v。需要从真实 βκ 的统计/步长/continuum 证据与解析机制进一步得到 uniform 尺度界。新实验预算未批准、R6 与确认集仍封存。Gate D 仍未通过；这不是 θ 的证明。
