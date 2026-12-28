# 原未补偿 Gaussian 基点：精确拆开 J 场 tadpole 与 quartic 质量 tadpole 的固定 h 响应

数学-only，固定正质量 r>0、原 Fourier cutoff 和 h=.004。这里处理原 H=0 未补偿物理分支的**局部 Taylor 系数**与已证明 normal-ordered anchor 的 J²u 系数差，不改任何原参数/协议，不把静态校准与时间箭头混用。

令 Γ_r 为独立 OU Gaussian，q_k=K_k+r，σ_R²=Σ_k q_k^-1。原 J 顶点 V_J=−2P(φ Kφ)，原 quartic tangent D=−Pφ³/6。记

    c_R=Γ[V_J]_0=−2 Σ_k K_k/q_k
    A°=V_J−c_R e0
    D°=−P(φ³−3σ_R²φ)/6.

A°,D° 使用**冻结 r 的 Gaussian Wick 参考**，所以 raw 真实 drift 在参数层面恰等于 normal-ordered drift，另外外加 H=j c_R 及质量 r′=r+u σ_R²/2。定义 F°(r′,j,u,H) 为以这些 frozen A°,D° 为顶点的真实 stationary fixed-h power arrow。原 raw H=0 则

    F_raw(r,j,u,0)=F°(r+u σ_R²/2,j,u,j c_R).

局部 stationary jet 的合法性由已有稳定化和正质量 tangent moments 支付；若需要 j² quartic 稳定剂，额外纯 gradient tangent 在任意被动 u,H 下都是可逆零箭头，不改变所需系数。

## 1. Uniform field exact translation

把 X=Y+m e0，m=H/r′。OU base 消除 H，无非零 Fourier 观测受影响。冻结的 normal-ordered顶点严格展开

    A°(Y+m)=A°(Y)−2m K Y,
    D°(Y+m)=D°(Y)−(m/2)P(Y²−σ_R²)−(m²/2)Y−(m³/6)e0.

−2mKY 是对角 gradient。定义 C2°=−½P(Y²−σ_R²)，也是 gradient cubic tangent（constant field part included）。j=0 所有 H,u family 都可逆；u=0 时 [jH] arrow 一样为零，因为 field shift 只在 order jH 增加 gradient diagonal drift，而第一阶 j arrow 与 H 无关。对 j u H 的混合系数，j m gradient 与 u D° 的组合是两 gradient perturbations，**完整 stationary+propagator** 精确零，唯一非零候选是 j A° 与 u m C2° 的二次箭头。因此

    [j u H] F° = (1/r) [j ε] F_{A°,C2°}.

这是数学参数精确搬运，不把实际外场当自由调参工具。额外 constant in C2° 的混合 j 作用也由同一 shift [jH]=0 消去。

## 2. 原未补偿 j²u coefficient 的 exact ledger

设 C°_{21}=[j²u]F°(r,j,u,0)，C°_{20}(r′)=[j²]F°(r′,j,0,0)（A° frozen reference）。由前述 exact substitution，以及所有 H-only、[jH]（任意 r′）零箭头：

    [j²u]F_raw = C°_{21}
                  + (c_R/r) [j ε]F_{A°,C2°}
                  + (σ_R²/2) ∂_{r′} C°_{20}(r′)|_{r′=r}.

原 H=0 的 J 产生零模 tadpole，所以不能误认为无外场即没有这一项。这里没有把内部 Gaussian constant 替换为真实物理外场；只是精确 Taylor 分解。

已证明 normal-ordered C°_{21}=O(1+R)。另两个 Gaussian quadratic-vertex mixed coefficient 的 connected graph 没有高 loop：四外部 roots b±,c± 与两个三价漂移顶点总 6 nodes、5 edges，connected graph 必是树；disconnected b pair/c pair 由 stationarity 在有号箭头消去，其它 charge-disconnected 不可能。所有内部 momentum 由外部子集电荷固定，只可能 0,±b,±c,±b±c；R≥4 都保留（R3 缺 b+c）。因此固定 r>0，这两个系数和 r derivative 为 low finite expression，R≥4 后不随高 cutoff 变；若 r′变化导致冻结 A° 出现 Gaussian constant mismatch，其混合一阶 jH 仍严格零，不影响 C20。

σ_R²=O(R) (固定 r>0, K=9|k|²)；c_R=−2(N_R−rσ_R²)=−(8π/3)R³+O(R²)（整数球格点计数）。所以原 uncompensated raw jet 的可能体积增长由唯一独立的低 mixed field/quadratic coefficient 控制：若该系数在真实 b,c fixed h 非零，则 [j²u] leading 为 −(8π/(3r))[j ε]F_{A°,C2°} R³+O(R²)，而不是来自高条件 trace 单项。它是场 tadpole 与 quartic-induced gradient cubic 的组合。具体低系数另待独立精确复算，不先宣告非零。

注意该结果仍是正质量 Gaussian 展开 u=0，不可交换 u,R 或直接外推实际 active g_R、固定 u_R、负质量。它也不授权改变原 H=0。真正物理独立场与质量校准必须只基于静态目标，不能因为该项对箭头不利就选择 H/r。Gate D 未通过，零物理积分。

## 3. 已独立复算的 low mixed coefficient

代理的 exact rational Wick 复算以 `F2(J+C2)−F2(J)−F2(C2)` 极化；pure C2 可逆严格零，完整 123/257 modes 与 charged-restricted 表逐字段一致。r=1, h=.004：

|cutoff| [j ε] fixed-h arrow (严格外区间) | c_R | 场 tadpole 对 [j²u] 的严格外区间|
|---|---:|---:|---:|
|R3|[−1.337995e−6,−1.337993e−6]|−237.664409|[.0003179933159063,.0003179937912352]|
|R4|[−1.448683e−6,−1.448681e−6]|−503.264704|[.0007290700145449,.0007290710210744]|

原 raw 正质量 Gaussian 局部 j²u 系数因此有严格正的 R³ leading（R≥4 的固定低 mixed coefficient 为负，c_R<0）；其余 Wick-normal-ordered connected 与质量修正 O(R)。这证明原未补偿展开的体积主部**不是**先前证明会在 fixed h 中消掉的自能 bubble，而是不同的 mean-field 方向。它不证明固定物理驱动下的原 M1 真实时间箭头或临界 exponent，因为局部 Taylor 非一致；也不声称真实 mass/field 校准已经通过。
