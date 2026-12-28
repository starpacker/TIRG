# 真被动 Gibbs：fixed h 高投影泄漏与一类边界的实际价格

零物理采样；仅原 M1 被动基点 μ (λ=J=0,r=u=1,原 R3 Fourier cutoff) 及一般同物理族数学。此处使用实际被动 Gibbs 而非原 .02 active 稳态；不混合两个证书。

设 T 为高动量且不含 b,c，P=Eμ[·|nonT]，Q=1−P。被动势高坐标 Hessian≥η=K_*+r>0，甚至全场 r<0 也可只对条件高子空间使用。实际条件 Brascamp–Lieb 给 ||Qw||²≤η^-1 E|∇_T w|²。被动生成器自伴，无需全局 gap。由 spectral λexp(−2λt)≤1/(2et) 与积分能量得

    ||Q S_t f||² ≤ Varμ(f)/(2e η t),
    ∫₀ʰ||Q S_t f||²dt ≤ Varμ(f)/(2η).

对 2<p<q, θ=(1/p−1/q)/(1/2−1/q)，Markov Lq contraction 与条件 Jensen 给 ||Q S_t f||_q≤2||f||_q。插值再积分：

    ∫₀ʰ ||Q S_t f||_p² dt
       ≤ (2||f||_q)^{2(1−θ)} h^{1−θ} [Varμ(f)/(2η)]^θ.

这为**实际被动**传播的带权乘法型高泄漏提供正幂（如 p=4,q=8, θ=1/3），不要求全局 Poincare 或 Gaussian dynamics；若权重 Lr 与归一化 f moments 有族统一界，才可用 Hölder 得乘法误差标度。该式不控制高泄漏的导数。

在已封存的 off-diagonal 对称 X=Q D_T P+P D_T*Q 中，对于低 f_i，X f_i=Q U_i，U_i=D_T f_i。故任意 w∈L² 的固定 h 端点：

    |⟨S_h w, X f_i⟩| ≤ sqrt[Varμ(w)/(2e η h)] sqrt[Eμ|∇_T U_i|²/η].

这消除了此特定端点直接依赖的高传播算符；特别 w=χ f_j 也成立（若对真实 score product 的方差付价）。但 ⟨w,X S_h f_i⟩ 不是同一类端点，需要低条件梯度与 high-high form。∂ℓ P v=P∂ℓ v−Cov(v,∂ℓ U|ℓ)，不能假设 P 与求导交换。真正 j² 账本还要 [B,X] 和 T2，不能以此宣告主部全取消。

## 原 R3 实际被动数值：独立 Gibbs 密度支配

为避免借用 .02 active 的密度证书，独立以 centered Gaussian γ_m, precision K+m 作数学比较。Z=∫φ²,Q4=∫φ⁴≥Z²，V=(m−r) Z/2−uQ4/24。Jensen normalizer 和点态抛物线上界给：

    μ/γ_m ≤ exp(3(m−r)²/(2u) − (m−r) EγZ/2 + u(EγZ)²/8), m≥r.

其中 EγQ4=3(EγZ)² 由完整 Fourier 正交平移不变性。对 m=1,2,3,4 全部计算；m=2 得上界 3.659152958307。指数由正有理级数及几何余项封闭。于是无任何物理抽样即可严格控制真被动高梯度源。用未归一化中心化功率 S_i−EμS_i；实际 Var(S_j)≤Eμ S_j²≤3.659153×2/(K_j+2)²。∇_T U_i 的 Gaussian squared norm 为 Σ_{k∈T,a=±i, k−a retained} s_a s_{k−a}(1+1_{k=2a})，exact Wick，无独立性假设用于真实 μ。

以下是上述单端点乘原 g=.02 作为系数的**被动基点数学价格**，并不是原 active 二阶响应或 IA/IB：

|K_*| b input, c propagated | c input, b propagated |
|---:|---:|---:|
|54|.000076525143|.000118348782|
|72|.000041735958|.000066412070|
|81|.000028494805|.000046622090|

对 Gaussian reference，另外已证指定高掩码下实际 mixed conditional kernel 以及 score 传播边界严格为零；真 Gibbs interaction interpolation 说明产生这些项的机制。以上被动真密度价格远未达到足以排除原 fixed-drive J² 的水平，且不能跨至 active conditional BL。保留负结果；下一步要支付实际 interaction-induced mixed commutator 及 score endpoints 的有号组合，不是继续单独堆叠无号边界。

复算 python tirg_passive_high_endpoint/endpoint_price.py。所有阈值保留；无门槛或原实验修改。
