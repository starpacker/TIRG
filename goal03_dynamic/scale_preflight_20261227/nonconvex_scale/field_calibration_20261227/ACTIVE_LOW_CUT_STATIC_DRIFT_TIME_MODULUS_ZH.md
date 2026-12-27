# 静态漂移 → 真实时间模数：实际低 cut 预测的中间频段有符号转置差

继 80bed3ec 的真实低 cut 投影熵恒等式，重访 309b5dd 的真实 hidden-residual transpose relaxation commutator。此前中间谱段尚需假定实际时间模数（几帧 ACF 不足以证明）；现在由**实际正向静态漂移二阶矩、真实平稳过程的坐标增量以及低 cut Fisher**直接推导。覆盖的是实际低条件投影的 bounded arm tests，不把它宣称为协作方完整联合 likelihood 的 12×12 判据。所有负幂仍条件于真实全尺度静态漂移界，R3–R5 已完成的有限开发数据仅显示相容趋势。本次没有新增任何物理轨迹。

## 1. 真正实际正反 Markov 时间模数，仅用正向漂移

物理单位 b(X) 为真实正向漂移，D=κ^-3，x 六真实低模坐标，ξ=C_wh x，κ=R/3。匹配相机各坐标方差 σ_phys²∼κ^-1，故 ||C_wh||及固定6维 Frobenius 范均 O(κ^1/2)。令 βκ=D^-1 E|b_L|²（前次投影熵静态量）。真实平稳正向坐标增量：
\[
\xi(X_t)-\xi(X_0)=\int_0^t C_{wh} b_L(X_s)ds+\sqrt{2D}C_{wh}(W_{L,t}-W_{L,0}).
\]
Minkowski / stationarity 给
\[
\boxed{\|\xi(X_t)-\xi(X_0)\|_2
\le C \kappa^{-1}(\sqrt t+t\sqrt{\beta_\kappa}).}
\]
**同一个两时增量范数精确适用于实际 reverse process**；stationary time reversal 只是交换两端，不需 bound reverse drift Jacobian 或假设被动凸性。对任意真实低变量 Lipschitz test F(ξ)，
\[
\|P_\pm^t F-F\|_{L²(\rho)}\le
\|F(\xi(X_t))-F(\xi(X_0))\|_2
\le C\,{\rm Lip}(F)\kappa^{-1}(\sqrt t+t\sqrt{\beta_\kappa}).
\]
包括 frozen white 线性坐标，及 bounded Gaussian emission test（其 Lip 由 Gaussian Bessel 控制）；时间 t 为实际物理时间，无低 SNR、无离散 ACF 插值。取 \(R_\pm=\lambda(\zeta-L_\pm)^{-1}\), \(\zeta=\lambda+i\omega,|\omega|\le C_0\lambda\)，在右半平面真实 Laplace 积分：
\[
\|(R_\pm-\lambda/\zeta\,I)F\|_2
\le C\,{\rm Lip}(F)\,m_\lambda,\qquad
m_\lambda=\kappa^{-1}(\lambda^{-1/2}+\sqrt{\beta_\kappa}\lambda^{-1}).
\]
若真正的全尺度 \(\beta_\kappa=O(\kappa^{-2})\)，则在物理 \(\lambda=\kappa^{-\alpha}\), 0≤α<2（快于宏观弛豫的中间时间谱），mλ=O(κ^-1+α/2)。这比仅凭实测几个有限 lag 的 ACF 强得多：任意真实时间 t 均有界。当前静态观测仍未给 β 的全尺度严格连续证书。

## 2. 加权 Sobolev smoothing：从 camera-only Lipschitz 扩展到真实条件 low arm

实际 arm 传播符号 ε，给定 cut low x 的 bounded witness
\[
f_r(x)=E[W(Y_{\rm arm})|x,\epsilon,r],\qquad |W|\le M,
\]
r 为 cut 在物理 gap Δ 内的位置。f_r 是**正常实际 arm 后验的 low projection**，非学出的替代动力学。由 actual low-cut score \(s_\epsilon\) 的 differentiation，
\[
|\nabla_x f_r|²\le M² E[|s_\epsilon|²|x,r].
\]
前次真实投影熵恒等式给 \(D\overline{\mathcal I}^{cut}\le C(C_{cam}/\Delta+\beta_\kappa)\)。在 white 坐标 π_w 上：
\[
\frac1\Delta\int_0^\Delta E_{\pi_w}|\nabla_\xi f_r|²dr
\le C M² \kappa²(C_{cam}/\Delta+\beta_\kappa).
\]
同一真实 stationary marginal projection identity 给 whitened Fisher \(I_{\pi_w}\le C\kappa²\beta_\kappa\)。记 \(A_\Delta=\kappa\sqrt{C_{cam}/\Delta+\beta_\kappa}\)，则上述 averaged gradient root 及 \(M\sqrt{I_{\pi_w}}\) 均≤C M AΔ。

问题：f_r 不是逐点 Lipschitz，不能直接将 1 节作用于它。需要一个**不假定 low marginal density 有统一正下界**的 mollification lemma。对任意正密度 p，bounded f 及 finite weighted gradient，真实欧氏坐标 u=f√p：
\[
\|\nabla(f\sqrt p)\|_{L²(d\xi)}
\le \|\nabla f\|_{L²(p)}+\tfrac12 M\sqrt{I_p}.
\]
用恒等式
\[
[f(\xi+a)-f(\xi)]\sqrt {p(\xi)}
=(f\sqrt p)(\xi+a)-(f\sqrt p)(\xi)
+f(\xi+a)(\sqrt{p(\xi)}-\sqrt{p(\xi+a}))
\]
及 Lebesgue H¹ shift inequality，严格有
\[
\|f(\cdot+a)-f\|_{L²(p)}
\le |a|(\|\nabla f\|_{L²(p)}+M\sqrt{I_p}).
\]
对普通 Gaussian mollifier \(f_\delta=G_\delta*f\)（方差 δ，只是数学测试函数，**不增加 cut observation，不给真实装置加噪声**），Minkowski 得
\[
\boxed{\|f-f_\delta\|_{L²(p)}\le C\sqrt\delta(\|\nabla f\|_{L²(p)}+M\sqrt{I_p}),\quad
{\rm Lip}(f_\delta)\le C M/\sqrt\delta.}
\]
因此 actual cut arm f_r 在 dr/Δ×ρ 的 L² 中，用真实 Markov semigroup contraction 与1节：
\[
\|(R_\pm-\lambda/\zeta)f_r\|_{L²(dr/\Delta;\rho)}
\le C M(\sqrt\delta A_\Delta+\delta^{-1/2}m_\lambda).
\]
取 δ=mλ/AΔ（AΔ>0，必要时用平凡 bounded test 上界），得
\[
\boxed{\|(R_\pm-\lambda/\zeta)f_r\|_{2,cut}
\le C M\sqrt{A_\Delta m_\lambda}.}
\]
对于真实 matched \(\Delta\asymp\kappa²\), βκ=Oκ^-2，AΔ=O(1)，中间频段 α<2：
\[
\|(R_\pm-\lambda/\zeta)f_r\|_{2,cut}=O(M\kappa^{-(2-\alpha)/4}).
\]
这是由实际静态 drift 与真实投影熵**共同得到的传播低 cut tests**时间模数。不把 full-state arbitrary arm 的隐藏部分未经投影地混入 f_r；后者正是仍需解决的区域。

## 3. 实际中间频段有符号 transpose relaxation：去掉原 modulus 假设

设 \(\mathscr H=-L_s\) 为实际 stationary symmetric Dirichlet 生成元，A=v·∇，\(L_\pm=-\mathscr H\pm A\)。真实任意时刻的 conditional posterior operator \(Q_r=I-\mathcal C_r^*\mathcal C_r\) 是 L²(ρ) 的自伴收缩（Q 可随实际 cut 变化）；令 R=R_+。先前的真实形式恒等式
\[
Q R A-A R Q
=\zeta[Q,R]+Q R\mathscr H-\mathscr H RQ.
\]
没有将原始 camera Q 当成某个预测矩阵。对真正 low projected f_r,g_r（bounded arm witnesses），commutator 项在任意 r 的双线性型：
\[
\langle f,[Q,R]g\rangle
=\langle Qf,(R-\lambda/\zeta)g\rangle-
\langle(R^*-\lambda/\bar\zeta)f,Qg\rangle.
\]
因为 R^*=R_-(\bar\zeta)，两侧都可用 2 节真实动态模数。真实 resolvent energy identity 还给 \(\|\mathscr H^{1/2}R_\pm\|_{op}\le\sqrt\lambda/2\)（对 λ||u||²+Dirichlet energy=λ Re〈input,u〉配方），故
\[
|\langle f, Q R \mathscr H g-\mathscr H R Qg\rangle|
\le\frac{\sqrt\lambda}{2}(\|f\|\,\|\mathscr H^{1/2}g\|+\|g\|\,\|\mathscr H^{1/2}f\|).
\]
上式是闭二次型等式，Q 不必保持 H 的 operator domain。真实 cut 熵为这些 f,g 给 averaged Dirichlet energy \(D\bar E|\nabla_x f|²\le C M_f²(C_{cam}/\Delta+\beta_\kappa)\)。按 r 的 Cauchy：
\[
\boxed{
\frac1{\lambda\Delta}\int_0^\Delta
|\langle f_r,(Q_rR A-A R Q_r)g_r\rangle|\,dr
\le C M_fM_g\left[
\lambda^{-1/2}\sqrt{C_{cam}/\Delta+\beta_\kappa}
+\sqrt{A_\Delta m_\lambda}\right].
}
\]

在 βκ=Oκ⁻²、Δ∼κ²、λ=κ^-α，0≤α<2 下实际低条件投影测试的**归一化有符号中间谱转置差**为
\[
O(M_fM_g\kappa^{-(2-\alpha)/4}).
\]
对真正单帧 Gaussian emission smooth tests 不需 mollifier，强度 Oκ^-(2−α)/2。实际物理中间频带（快于 ordinary clock）有明确正幂余量，不依赖经验时间关联函数插值、被动 Hessian、reverse drift 误差近似。原始静态 R3–5 只显示 βκ∼κ^-2 趋势；全尺度真正证明仍待。不能把本式的 bound 用于 λ∼κ^-2 的临界低频，后者无额外幂。

## 4. 为什么仍未得到原 KL / Gate D

- 本节针对 bounded scalar arms W_L,W_R 的实际 **low-projected** f_r,g_r 与真正 Q_r。原五帧 KL 涉及任意 joint W(Y_L,Y_R)、hidden prediction covariance 以及 actual Eq.13 平方根 density 加权。不能从 separable bounded witnesses 自行推出对任意联合 W 的无维数上界，也不能把 scalar transpose residual 冒充原12×12瞬时回归矩阵。
- 此式是归一化物理谱 λ、归一化时间 Δ 的中间频段结果。临界频段 α≈2、真正 static signed curl feedback、最终 time integration 与 tails 仍缺闭合。下一步将 actual signed joint W 表示引入此低投影 functional estimate，或直接利用新静态 drift identity 控制 critical zero-total source。
- 120 个解析 stationary rotating OU coordinate modulus 对照均满足上界，最大 exact/bound .99779；60 个 Gaussian weighted sine mollifier 对照无正违例。解析 OU 只是代数校准，不是真实 TIRG 模型数据。

本轮零新增模拟、R6 和确认集不动，Gate D 仍未通过。
