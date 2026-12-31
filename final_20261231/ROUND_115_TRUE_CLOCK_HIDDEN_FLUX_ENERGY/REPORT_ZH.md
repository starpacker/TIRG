# R115 — 实际 q 的标量 Poisson 时钟、真实积分时钟及隐流补偿的精确能量关系

原深负质量固定驱动 M1 连续真稳态、F=0、物理 V=R³；无新积分、无确认集。R113 将磁性响应分成正 scalar Stein 通量和两条真实 hidden compensation。本轮将 q current-memory 直接连接**独立真实动态时钟**，不假设平衡 FDT 或 Markov 投影。

## 1. 同一真实边缘律的数学标量基准

q=<X,e0>，m=E q，s²=Var(q)，χ=Vs²，p(q) 真边缘，D=1/V。令

    k(q)=−p(q)^(-1)∫_(−∞)^q (x−m)p(x) dx>0, E k=s².

只用 p 定义数学一维零通量 generator L_m=D∂²+D(∂log p)∂。它不是原 q 的真实路径律。若 g 满足 −L_m g=q−m，积分给

    g'(q)=V k(q).

原完整 generator L=S+A（S=对称可逆部分，A=j·∇反对称 part），真 Poisson ψ=(-L)^−1(q−m)，u=∇ψ。固定 R 采用各 Poisson/能量矩有限的情形或截断极限；并不预设 R 一致。真 Green-Kubo 积分时钟（带符号协方差）

    T_q := E[(q−m)ψ]/s²
        = (1/s²)∫_0^∞ Cov(q_t,q_0) dt
        = D E||∇ψ||²/s²≥0.

标量基准自身的 Green-Kubo 时间

    T_m = E[(q−m)g]/s² = D E[g'(q)^2]/s²
        = χ E[κ(Z)^2],  κ(Z)=k(q)/s², E κ=1.

因此这个标量模型总有 T_m≥χ。但实际 q 非 Markov，不能将 T_m 当成 T_q。

## 2. 完整 current-memory 能量恒等式

双线性 Dirichlet ℐ(f,g)=D E<∇f,∇g>，设 h=ψ−g(q)，J(q)=E[j_q ψ|q]。R113 的精确 q Poisson flux 给

    D E[u_0|q]=k(q)−J(q),   R_F/χ=1−E[J]/s².

于是

    ℐ(g,ψ)=V E[k(k−J)],
    ℐ(h,h)=ℐ(ψ,ψ)−ℐ(g,g)+2V E[kJ].

令 j̃(Z)=J(q)/s²，严格推出

    2 E[κ j̃] =
       E[κ²] − T_q/χ + ℐ(h,h)/(s²χ).                     (1)

此处 hidden gradient cost 非负，没有将 J 强行与 k 或其他历史独立。Cauchy 给

    T_q/χ ≥ [E κ(κ−j̃)]² / E κ².                          (2)

若 Gibbs 可逆，j=0，(1) 精确退化为

    T_q = T_m + ℐ(h,h)/s² ≥ T_m ≥ χ.

若 j≠0，即使 q 边缘的静态流为零，也不能据此断言 T_q≥T_m；(1) 显式保留 full-state current-memory。

定义 ν(dq)=p(q)k(q)dq/s² 为归一的正 Stein 载荷测度，则

    E_ν[J/k]=1−R_F/χ,
    E_ν[Ω J/k]=E[Ω j̃],
    E_ν[Ω]=E[Ω κ].

R113 的完整磁性分解除以 χ 变为

    (18R_a+6τ+z)/χ
      = E_ν Ω − E_ν[Ω J/k]
         + E<~C−E[~C|q], w>/χ,                   (3)

其中 w=u−E[u_0|q]e0，Ω 为其条件正磁性载荷。第 (1) 式控制的 weighted J 与 (3) 的 weighted J 不同；不能由某个标量时钟直接代替另一权重。但它把“抵消正 scalar 磁性载荷”的 q 隐流成本，与真实积分时间、可逆标量预测和 hidden gradient energy 联系到同一实际路径。

## 3. 对深负临界候选的直接必要条件（非无条件排除）

若实际共同临界族存在并且 T_q∼R^z，χ∼R^(2−η)，标准化密度的 Stein kernel E κ² 有界（需独立证明），则：

- 若 E(κ j̃)→0，(2) 给 T_q/χ 下界至少 Eκ²−o(1)≥1−o(1)，特别 z≥2−η。
- 若同时 FDT 表观恢复 R_F/χ→1，仍只说明 E_ν[J/k]→0，不能令 E_ν[Ω J/k] 或 E κ j̃ 为零。它们分别是不同的条件 covariance。
- 若还声称标准化 Ω 无波动地收敛正值、J/k 在 ν 下二阶一致受控以及非零 mode 项为 o(χ)，那么 (3) 的严格正 scalar loading 无法抵消，即原 active 扰动必须有非零 magnetic response（并不直接证明 F=0 深负质量无临界，因为临界质量和中心可移动）。

这些都是对真实同一过程的可证伪分解。当前原固定负质量缺独立 T_q、κ 尾矩、J_ψ、w covariance 的所需界；不以标量代理的时钟、已有近零质量混合或原 R3 单盒替代。Gate D INCONCLUSIVE，0 新积分/确认。
