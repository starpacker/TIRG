# 原四臂 posterior 与固定物理符号 H 的精确比较：B 端可独立降低尾要求

原零场、同一实际相机 C 的原五帧 movie Y。为了标记分析而等权随机 σ∈{±1}（固定物理驱动符号分支）与 ε∈{±1}（放映方向）。m 是原真实四臂 movie 混合，定义真实读片后验
    d(y)=E[σ|Y=y], w(y)=E[ε|Y=y], j(y)=E[σε|Y=y].
在 B 相机 p_B=||d_B||₂,m，J_B=||j_B||₂,m（须与原项目最终 frozen 定义核对，不能换成 latent norm）。H_σ 是物理符号固定 σ、仅正倒片混合下的后验二矩（三角 H，而非 KL），原 Gate D 要比较这些实际 fixed-drive arms。以下恒等式只依赖原 joint probabilities。

## 1. 精确 fixed-arm formula 与双侧界

四个条件概率是 (1+σd+εw+σε j)/4，故每个 arm 的电影边际 m_σ=m(1+σd)，方向后验
    w_σ=(w+σj)/(1+σd)
（零 arm 质量处置零，且 numerator 也零）。因此
    H_σ=∫ m (w+σj)²/(1+σd),
    H_avg=(H_++H_-)/2.
在 |d|<1，
    H_avg integrand = (w²+j²−2d wj)/(1−d²)
                    = w²+(j−d w)²/(1−d²).
在 |d|=1 取原概率定义的连续/零质量约定，j=d w, H_avg integrand=w²。特别
    H_avg ≥ (||w||₂²+||j||₂²)/2, H_avg ≥ ||w||₂².
这给原固定物理符号 H 对实际 mixed posterior J 的 lower bound，不需要假定 d 小或 hidden sign saturation。原零场 field flip 连同驱动 sign flip 是物理对称，原 camera 高斯 readout 映射相应符号，故 H_+=H_-；有独立 conjugate-field 或不对称 detector 时不能自动用此等式。

令 S²=||w||₂²+||j||₂²，P=||d||₂。由于真实 conditional probabilities 给 |w+σj|≤1+σd，逐项
    | (w+σj)²/(1+σd)−(w+σj)² |
       ≤ |d| |w+σj|.
零 arm 处两边都以0解释。两项平均、实数恒等式 (|w+j|+|w−j|)/2=max(|w|,|j|) 再 Cauchy：
    **|H_avg−S²| ≤ P S.**
这无需对 (1−d²)^−1 做任何高矩/极端分母估计。合并：
    **S²/2≤H_avg≤S²+PS.**

## 2. 对 B 端 actual critical matching 的直接用法

若独立证明 B 上 ||w_B||₂≤J_B ξ^{o(1)} 且 p_B≤J_B ξ^{o(1)}，上述式立即给固定物理符号 H_B=J_B² ξ^{o(1)}，即使 d_B 在稀有电影上恰好饱和。若 p_B=o(J_B) 且 ||w_B||₂=O(J_B)，还得到 H_B=(J_B²+||w_B||₂²)(1+o(1))。这些前提须由原实际 p/J scale/source 证明，不能用 θ 的预期值倒推。

对 A 端，目标是其 fixed-arm H_A≈p_B² H_B。若 A 的 P_A 远大于 target S_A，以上保守 PS 价可能过宽；仍需真实 A posterior tail 或 signed source decomposition，不能用 B 命题套 A。原 Gate D 还要求真实 KL 同幂、时钟和 critical 指数。本条只将固定物理符号的 H 与真实输出 mixed posterior 范数清楚连接，未宣称 p_B/J_B 关系已证。无新增物理样本。
