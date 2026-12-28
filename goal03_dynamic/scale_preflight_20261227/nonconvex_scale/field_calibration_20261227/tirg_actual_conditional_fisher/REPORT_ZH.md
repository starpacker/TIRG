# 真 active high score debt：真实被动条件 Gibbs comparator 与有号 Fisher 平衡

继承 `tirg_actual_high_affinity/REPORT_ZH.md`。原实际 active invariant ρ, 漂移 b=−G+B，G=∇U 原势梯度，B=gP|∇φ|²（原 λ=J）；v=b−∇logρ 真 divergence-free current。定义真实被动 μ∝e^-U，u>0, high conditional Hessian≥η=K_*+r>0。允许 nonconvex low。仅数学：不把被动 μ 改成原 active，也不改变真实 H0/actual calibration。真实 high conditional μ_H|L 与任何 uniform conjugate field H 无关（H 仅依赖低零模），可选 hybrid comparator μ̃=ρ_L μ_H|L，使低 marginal exactly matched 但高参考仍是真实势能。

令 s=∇log(ρ/μ)=B−v，s_T=∇_T log(ρ_H|L/μ_H|L)（hybrid 与 passive 高 score 相同）。这一步真实 **大 K,r,quartic** 从 score difference 中严格消去，避免 reference Gaussian D 中把真实相互作用当 error。条件 BL 与 strong convex LSI 给

    KL(ρ_H|L || μ_H|L) ≤ (2η)^−1 Eρ[|s_T|²|L],
    1−a(L)² ≤ KL(ρ_H|L || μ_H|L),

a 为 conditional affinity。第二式由 Jensen log affinity (Rényi 1/2 ≤ KL)，1−a²≤−2log a。因此实际 high gap transfer 的 deficiency D_aff≤(2η)^−1 Eρ|s_T|²。但若 high score energy 随体积广延或更大，**此全高 affinity 价格不会小**；不能把总相对 Fisher 熵产生的有限性当作 uniform high Poincare。更有意义的是实际可达 test direction 的局部/带权 affinity。

## 有号 high Fisher balance 的精确低反馈

设 h_L=dρ_L/dμ_L, ℓ=log(ρ_H|L/μ_H|L)=log(ρ/μ)−log h_L。真实 stationary current 对任一合法 test divergence identity Eρ v·∇ℓ=0。finite-R true quartic tails/score domain下可局部化，若积分的低项未付则保留 form pairing。于是

    Eρ |s_T|² = Eρ B_T·s_T + Eρ v_L·(s_L−∇_L log h_L).

注意右侧**有号低 conditional flux**不能丢。利用真实条件 score 微分，

    ∇_L log h_L = Eρ[s_L|L] + E_μ[G_L|L] − Eρ[G_L|L].

故真实 high relative score 的 extra term 精确是
    Eρ_L Covρ(v_L,s_L|L) + Eρ_L [Eρ(v_L|L) · (Eρ(G_L|L)−Eμ(G_L|L))].

这里内积按实际向量分量。分别是 actual low conditional score/current covariance 与不同真实 high conditional equilibrium 导致的 physical low mean force difference。低 marginal current 并不必然为零，即使某些 power statistics 静态均值相同。全场相对 Fisher balance Eρ|s|²=Eρ B·s≤Eρ|B|² 不解决这个 signed conditional 反馈。

这一式给 true active high coercivity 的另一路：证明实际 relevant score direction 和低 conditional flux 的 uniform/relative estimate；不是套用 passive Hessian。仍未给 actual source 的带权 score² 或高条件全 affinity lower，也无真实 critical η 的证明。原 H=0、已有512/512、确认全不改。无 Gate D PASS。
