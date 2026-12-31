# R112 — 深负质量下真实 coherent 磁性响应的严格正系数及中心化形式

原三维 M1 原 F=0、τ∈[-.234,0]、a=.18√3、实际连续真稳态、原球截断。无新增物理积分/确认集。R111 的真实 response Ward 还留着“显式正源 + 联合残差”。本轮把残差中的**完整空间常量投影和扩散均值精确处理**，得到比裸 Ito 源更强的有号系数。不能将均值系数误称为高维真实 response 全符号。

## 1. 实际恒等式：全部常量漂移投影完成平方

沿 R111 记 R_F=E∂_qψ_T，R_a=E<β,∂ψ_T>，z=E||X||²，Q=E∫X⁴，Y_2=E||PX²||²，G_d=E∫|∇X|²，I=E∫X|∇X|²，m=E q，t=-τ≥0。

其剩余 drift 向量

    C=−P(X PX³)/9 + P(X² PX²)/6
       +2a P[X P|∇X|²−∇X·∇PX²].

空间平移不变性 E C= c₀e0，精确

    c₀ = −Q/9 + Y_2/6 − 2a I,

因为 <X,PX³>=Q, <X²,PX²>=||PX²||², ∫∇X·∇PX²=∫∇X·∇X²=2I。

实际无权 radial stationarity 给

    9G_d=n+t z−Q/18+a I.

故 R111 Ward 中的 coherent 系数完全等价于

    C_coh = 2n+6t²+c₀
          = 18G_d +6t²−2t z +Y_2/6−4a I
          = 18G_d +(z−6t)^2/6 +(Y_2−z²)/6−4a I.           (1)

最后一个非负项来自每个场的零模 <e0,X²>=||X||²，再用 Jensen。没有独立化任何真实 joint moments。

采用既有原实际无权矩界 ROUND_12/REPORT_ZH 与 ROUND_41/42 的严格极限余量：G_d>.344，A=E∫X²|∇X|²<4.81，a<.312；I≤√(A G_d)。在 G_d≥.344，18 G_d−4*.312√(4.81G_d) 单调增。于是对于原物理大 R 深负质量候选的真实分布

    liminf C_coh ≥18*.344−4*.312√(4.81*.344)
                    >4.5866.

保守记录 C_coh>4.5（充分大 R）。即完整**drift 常量投影**的正系数至少约 .25（除18），不是只剩 n/9+τ²/3。该结果利用的是原稳态二次能量 identity 和已证明实际梯度矩，不是拟合有效 field。

## 2. 扩散扰动在真稳态的常量投影严格为零

令 S=∇logρ，M_X=P X P。其 state divergence 精确 div M_X=N e0。对真稳态直接分部积分（不调用 Gibbs）：

    4D E tr(M_X Hess ψ_T)
       = E<−4D(M_X S+N e0),u_T>, u_T=∇ψ_T.
    E[M_X S+N e0]=0.

第二式来自实际坐标逐项 IBP，且每个固定 R 的矩及 score 截断按原证明控制。因此定义 ~C=C−4D(M_X S+N e0)，E ~C=c₀e0。完整真实 Ward 改写为

    18 R_a(T) = C_coh R_F(T)
      + E<~C−c₀ e0, u_T−R_F(T)e0>
      −6τ(1−r_T)−z + E<PX²,∇P_T q>.                      (2)

这比把 positive Ito field 当临界 shift 更强：扩散项在任意真稳态的平均不生成额外常量源；它只能通过随场变化的 response covariance 改变答案。

## 3. 自然中心化后的独立等价 Ward

为降低 diffusion Hessian 范数，取固定常数 c 的坐标 deformation Φ_c=PX²−2c X（仅用于 generator 对易子，非改变原模型）。额外径向恒等式：

    ℛ_T([L,D_X])=m−E<X,∇P_T q>,
    [L,D_X] = [P X³/9−aβ]·∇ +2D Δ_state.

故从原 R111 减去 2c 倍此恒等式，得到

    (18−2ac) R_a
      = C_coh(c) R_F
        + E<~C_c−E~C_c,u_T−R_F e0>
        −6τ(1−r_T)−z+2cm+E<PX²−2c X,∇P_T q>,
    C_coh(c)=C_coh−(2c/9) E∫X³
            =C_coh−4c(a G_d+t m),
    ~C_c=C−(2c/9)PX³−4D[(M_X−cI)S+N e0].

取 c=m，原真实无权 m envelope −2.11<m<2.38（ROUND_41），并有 z≥m²。由 (1) 对 m≥0：

    C_coh(m)≥18*.344−4*.312√(4.81*.344)
               −4*.312*.344 m−4t m²+(m²−6t)_+²/6.

这里在 G_d≥.344 时系数 (18−4 a m)G_d−4a√(A G_d) 单调增，故取最低 G；t 部分随 t 增大单调不增，最坏 t=.234。令 x=m²，当 x≥1.404 时

    −.936 x +(x−1.404)^2/6 ≥−2.628288，

x≤1.404 也满足该下界。用 m≤2.38，最终 C_coh(m)> .9366（严格极限余量）；m<0 时 −4 a m G_d≥0，结果更强。因此保守 C_coh(m)>.9，与未中心化 >4.5 同样严格（两者不可直接相加）。同时 Hess 项的 Hilbert-Schmidt 杠杆降为

    E||M_X−m I||_HS² ≤ N(z−m²).

在实际 q 的涨落/解禁研究中，中心化常数允许在这一族严格 Ward 中按真实响应方差优化。

## 4. 对深负质量的真实限制

若真临界族 R_F>0 发散、(2) 的末端项/R_F→0，则要消除主动扰动的 magnetic loading，实际联合 covariance 必须至少给出 −(4.5−o(1))R_F（未中心化形式）。中心化形式保留另一严格正系数和更低的 diffusion HS 代价。这是新增的实际有号**负反馈要求**，不是只知道底层正源。

仍未获得这个 covariance 的真实统一上/下界。它包括局域乘积 P(X PX³)、P(X²PX²)、活性项与实 score，并与真实 state-dependent 长时梯度相关，不能独立化。即使 R_a/R_F>0，若要无条件确定原 F=0 深负质量临界族，也须控制 mass 响应及 critical center 移动；非平衡 R_F 与涨落 susceptibility 不等价。

矩界来源：原夜间 ROUND_12/REPORT_ZH.md（真实平方和径向 identity），ROUND_41/42（unweighted mean envelope 及 G 上/下），此处只使用其中实际无权极限。无新增物理积分/确认，Gate D INCONCLUSIVE；原 R3 同盒结果范围不变。
