# R113 — 真实 q 条件磁性载荷正号与 Poisson 通量：把深负质量缺口压到两条隐反馈

原 M1 固定深负质量候选，F=0、a=.18√3、实际连续稳态及原球截断；0 新积分/确认。R112 得完整常量 projection (C_\mathrm{coh}>4.5) 的严格下界，但真实磁性 response 仍可因 covariance 抵消。本轮进一步得到**每一个已冻结 regular slow q 典型窗口的同一有号系数**，并由真实 Poisson 方程导出正 scalar Stein 通量与非平衡 current-memory 的精确分裂。是适用于候选族的必要条件，不是深负 τ 的无条件临界性排除。

## 1. 条件 score 的 exact radial Ward

写 (q=\langle X,e_0\rangle, Y=X-q e_0, s_q=\partial_q\log p(q))，p 是实际 q marginal 密度；S=∇_X logρ 全态 score，M_X=P X P。原真稳态逐 q 条件高方向分部积分：

    E[<X,S>|q]= q s_q(q) + E[<Y,S_H>|q]=q s_q(q)−(N−1).
    E[<e0,(M_X S+N e0)>|q]=q s_q(q)+1.                  (1)

条件值由实际条件密度 ρ(Y|q) 的 divergence 确定，不能假定高模与 q 独立或 Gibbs。R112 记 ~C=C−4D(M_X S+N e0)，其条件常量分量

    c(q)=E[<e0,~C>|q]
        =E[−Q(X)/9+Y_2(X)/6−2a I(X)|q]−4D (q s_q(q)+1).

对任意固定非负光滑紧支撑典型窗 f(Z)，Z=(q−m)/s, s²=Var(q)，E f 有正下界，1D IBP 精确给

    E_f[D(q s_q+1)]=−D E[q f'(Z)]/(s E f)=o(1)

当 s²≫D，m 有界、s→0。这消掉的是真实**条件均值** score 项，不是全态 current 或条件 covariance。

## 2. 深负候选的每个正规典型窗口都有正磁性 coherent 系数

在已明确的 regular slow q slice 假设（原主线 ROUND_02/12 的实际加权 stationary moment transfer，包括 E_f L||X||²=o(1)，同样的真实 gradient floor/cap）之下，沿用其实际条件 moment bounds G_f>.344、A_f<4.81（有 o(1) 余量）。没有对任意非正规慢支路宣称该加权界。

定义真实条件系数 Ω(q)=2n+6τ²+c(q)。真实 radial 方程及 (1)：

    E_f Ω =18G_f−2t z_f+ Y_2,f/6+6t²−4a I_f+o(1)
          =18G_f+(z_f−6t)^2/6+(Y_2,f−z_f²)/6−4a I_f+o(1)

其中 t=−τ，Y_2,f≥z_f²，I_f≤√(A_f G_f)。因此与 R112 无权证明相同，

    liminf E_f Ω ≥18*.344−4*.312√(4.81*.344)>4.5866.

这在每个固定非负典型窗成立，条件中的 sign 不能仅靠改换 q 的典型标准窗口消除。它不是逐 q 下界；不可把固定窗的 o(1) 当成所有 R 依赖尖窗的统一余量。也没有排除非 Ising 型或非正规慢支路。

## 3. 原实际非平衡 Poisson 方程的 q 通量

在每个固定 R，令 ψ_T=∫_0^T P_s(q−m) ds，u_T=∂ψ_T，j=b−D S。真 stationary current 满足 div(ρ j)=0，故

    ρ Lψ_T=div[Dρ ∇ψ_T+ρ j ψ_T].

积分全部 Y（平滑截断，固定 R 的矩界保证边界项），得真实边缘通量恒等式

    ∂_q[p(q)( D E[u_{T,0}|q] + E[j_q ψ_T|q])]
       = p(q)(E[P_T q|q]−q).

通量常数为零（通量积分可积且 rhs 的总积分为零），从而

    D E[u_{T,0}|q]+E[j_q ψ_T|q]
      = p(q)^(-1) ∫_{−∞}^{q} p(x)(E[P_T q|q=x]−x) dx.

固定 R 长时 Poisson ψ=(-L)^−1(q−m) 存在时（原有限维一致椭圆、四次耗散给每个固定 R 遍历与矩控制；不假设 R 一致混合），

    D E[u_0|q]+J_ψ(q)=k(q),
    J_ψ=E[j_q ψ|q],
    k(q)=−p(q)^(-1)∫_{−∞}^q (x−m)p(x)dx >0.              (2)

k 是真实 q marginal Stein kernel，在正的平滑边缘全支撑内严格正；即使原完整路径不可逆也成立。且 E k=s²（分部积分或累计尾积分）。因此积分 (2) 得 R_F=χ_R−V E[j_qψ]，与已证 field response–fluctuation 差一致。**若实际条件磁性响应 E[u_0|q] 为负，则明确需要 J_ψ(q)>k(q)，而非通常标量有效漂移能造成该符号。**

## 4. 与 R112 的精确深负质量分解

完整 Poisson gradient u 可写 u=\bar u(q)e0+w, \bar u=E[u_0|q]。空间平移不变性使 E[w|q]=0。R112 Ward 在固定 R 长时末端消失时，结合 (2) 得

    18 R_a+6τ+z =
       V E[Ω(q) k(q)]
       − V E[Ω(q) J_ψ(q)]
       + E<~C−c(q)e0,w>.                             (3)

其中第一项是**正 scalar Stein flux 加权的磁性投影**；第二项是完整 q current 对 Poisson 历史的条件 covariance，第三项是真实其他非零 mode/场适应 gradient 的 covariance。两条隐反馈不是同一个量，不得用其中一条替代另一条。

在正规 χ_R=Vs², Z 密度 p_R 的候选中令 κ_R(z)=k(m+s z)/s²。恒等式 κ_R p_R=−∫_{−∞}^z y p_R(y)dy。若另有局部密度一致收敛至正连续 p、第一矩一致可积，则 κ_R 紧窗上一致收敛至 κ>0。对任意固定非负光滑紧支撑 φ，在本节加权 cap 下用固定连续/光滑逼近（score correction 的绝对均值由 D E|q s_q|≤√(D E q²)√(D I_q)→0 控制），得到

    liminf (V/χ_R) E[φ(Z) Ω(q) k(q)]
        ≥4.5∫ φ(z)κ(z)p(z) dz.

这是严格的典型窗口正贡献，**不自动约束非典型尾部**；要推出全局第一项 ≥(4.5-o(1))χ_R 还需 Ω κ_R 的相应尾部一致可积（单有普通矩不够）。即使第一项为正，另外两条真实历史/跨模式反馈仍可抵消。

因此若真实深负质量常规临界族仍可能存在，必须解释 (3) 中的 q current-memory 与其他 mode covariance 如何合起来抵消严格正磁性 scalar 通量，或指出上述正规窗口/密度假设失效。没有把局部 sign、coherent sign 或 1D reversible Stein 通量冒充完整实际 M1 的响应。下一步优先对 J_ψ 与 w covariance 分别找出真实定量控制或构造反例。当前尚不能判定原固定深负质量临界性。

Gate D INCONCLUSIVE。保留原 R3 单盒同协议严格结果；所有后续 gate 依赖不变。
