# 从真实 clamped high score 到全耦合 weak current 的精确 lifting（不丢 low flux）

数学-only，原 Galerkin true passive Gibbs μ(x,y)（x low retained, y safe high shell），signed physical first-order perturbation V=(V_l,V_H)（J vertex 或任意明确源）。本文件解决同一被动基点的**全耦合一阶 stationary score 与 clamped high conditional score 的区别**；尚不是 actual finite fixed drive ρ，也不改变原实验。

用 engineering SDE generator L=Δ−∇U·∇（若 normalized physical coordinates，则所有能量/force covariance相应乘 V=R³ normalization）。P=Eμ[·|x], Q=1−P；−L 的 true Q form compression A≥η>0 by conditional high convexity η=min(K+r)，不需低 global gap。全场一阶真实分数 χ 满足

    Lχ=divμ V,   E∇χ·∇f=E V·∇f.

实际 high clamped 该 x 的分数 χ_H(x,y) 满足

    L_H χ_H=div_{μ,H}V_H,  Pχ_H=0.

χ_H 可由此前真实 safe-shell score-free Poisson tensor定价，并非自动等于 Qχ。令 w=Qχ−χ_H (P w=0), χ_l=Pχ。对任何 q∈Q true form domain，消去 high forcing 得**精确 lift residual**

    <w,Aq> = E[(V_l−∇_l(χ_H+χ_l))·∇_l q].

证明：全场 energy test与逐条件 high test 相减，∇_H χ_l=0；χ_l 只在 low derivative。若 χ_H 的 low derivative 不具备全域 energy，先取 finite polynomial core/局部截断并以 form pairing read；该项不能忽略。w 的真实方程不是独立 high Markov stationary generator，而是 Q full coupled A，保留所有 low forcing。

全场一阶 stationary current v=V−∇χ（true weighted divergence-free）。其 low marginal conditional projection满足

    P v_l = V_l^inst − ∇_l χ_l − Cov_{μ}(w,G_l|x),
    V_l^inst=P(V_l−∇_lχ_H), G_l=∇_l U.

因为 P w=0，conditional derivative 0=∇_l P w=P∇_l w−Cov(w,G_l|x)。V_l^inst 恰是之前 real conditional instantaneous J drift，已有 physical thin-shell mean+gradient Θ(ũ n)、residual O(n²+R^-1 n) 归一化结果；最后 covariance 是实际 full weak response 的额外 physical feedback，并不已付。

## Signed dual for the actual correction

对 low vector test W_l(x) 且 div_{μ_l}W_l=0，gradient χ_l 在 marginal IBP 恰消。定义 F_W=Q(G_l·W_l)，真实 conditional centered scalar。则

    <P v_l,W_l>_{μ_l} = <V_l^inst,W_l>_{μ_l} − <w,F_W>_μ,
    <w,F_W> = E[(V_l−∇_l(χ_H+χ_l))·∇_l A^-1 F_W].

最后式由 exact w equation 与 A^-1 F_W，全部实际 full passive inverse 而非 clamped. 仅知绝对 norm 时
    |<w,F_W>|≤||w||_A ||F_W||_{A^-1}≤η^-1/2 ||w||_A ||F_W||₂,
而 η engineering~cR² 可给 high dual factor R^-1，但 source norm 与 actual low score/drive residual 的物理 scaling 必须另证。更好的有号定价应直接处理 low derivative ∇_l A^-1 F_W，不把两边绝对值乘积当成必然 cancellation。原 camera f,g 的完整 signed memory 还包括 time-evolved high source，不能只测 marginal current。

特别对于 local gradient quadratic drift P_low x²（potential 为 ∫x³/3），W_l solenoidal 测试严格零；此是瞬时 projection 的真实 reversible cancellation，不代表它在与 J 的混合动力学中无效。先前 exact field redundancy Ward 将该 generated gradient 与 physical conjugate field response 联系起来。要证明 Jp dominant，需要本式的 non-gradient feedback 与 full time memory 一起相对压低。

没有新增物理实验，原 512/512 保持封存，Gate D 未通过。
