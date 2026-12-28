# 真主动 parity mixture 的可达弱 Q 隙：向 full passive high gap 的严格转移（不假设密度比一致有界）

原 actual +/− steady densities ρ±、ρ_s=(ρ++ρ−)/2，d=(ρ+−ρ−)/(ρ++ρ−)，被动 Gibbs μ。固定 high safe H（physical K′+r̃≥c>0），P_s=E_{ρ_s}[·|low]、Q_s=I−P_s。ν_x=μ(high|low=x) 具有 Hess log−ν≥Vc（V=R³ normalized ψ=X/√R）；η_eng=cR², D_eng=R²/V。ρ_x=ρ_s(high|low=x) 真条件密度，h_x=dρ_x/dν_x。与 full active mixture 的 h_s=log(ρ_s/μ) 区别：∇_H log h_x=∇_H h_s=G_H，归档 actual parity identity G=P_grad^{ρ_s}(d b_1)（工程 X 坐标下 D=1；这里变换到 ψ 坐标，梯度需一致换算；仅用 G_H=∇_ψ,H log(ρ_s/μ)）。
这是一条实际 measure 的 reachability pricing inequality，非自动证明高动态真实主动谱隙。

## 1. 条件 square-root lift

固定 x，令 g=f−E_{ρ_x}f；E_ν h g=0。记 H_x²=∫(√h−1)²dν (未除 2)。则
 |E_ν(g√h)|=|E_ν(g√h(1−√h))|≤||g||_{ρ_x} H_x.
故
 (1−H_x²)||g||²_{ρ_x}≤Var_ν(g√h).
真实 safe ν Poincaré 与 product rule 给任意 ε>0
 Var_ν(g√h) ≤ (Vc)^{-1} E_{ρ_x}||∇_H f+(g/2)∇_H log h||²
 ≤ (Vc)^{-1}[(1+ε)Eρ||∇_H f||²+(1+1/ε)Eρ g²||G_H||²/4].
该不等式在右端有限时由 H¹截断成立，不要求 pointwise h lower。若 H_x²≥1 则不直接除以 1−H_x²；保留非负误差项。可使用第一条不拆项的 signed Dirichlet，保留梯度与 parity defect 的交叉。

令 η=cR²，E_ρs^{eng}(f)=D_eng E||∇f||²。对低 x 的真实 marginal 平均，ε=1:
 **||Q_s f||² ≤ (2/η) E_ρs^{eng}(f) + E_{ρ_s}[H_x² (Q_s f)²] + (D_eng/2η) E_{ρ_s}[(Q_s f)²||G_H||²].**
最后两个是与实际达到 f 相关的明确欠费。不出现全局 active/passive likelihood ratio。

## 2. 有界实际方向的 additive gap

safe conditional ν_x log-Sobolev: KL(ρ_x||ν_x)≤(2Vc)^−1 Eρ_x||G_H||²；且 H_x²≤KL(ρ_x||ν_x)（Hellinger convention 如上）。因此若 ||f||∞≤M，||Q_s f||∞≤2M:
 **||Q_s f||² ≤ (2/η) E_ρs^{eng}(f) + (4 M² D_eng/η) E_{ρ_s}||G_H||².**
常数：第一 Hellinger 项≤4M² E H²≤2 M² D_eng/η times Fisher；第二≤2M² D_eng/η。同样可用实际 reachable weighted Fisher 和 Hellinger 而不是 M² 全局收费。

这明确指出，如果 e.g. 实际高 parity gradient engineering energy D_eng E||G_H||²=o(R²) 且 bounded reachable tests，条件方差的额外项为 o(1)；若有更强 rate 则相同比例进入方向。对 Q-restricted reversible actual L_s 的 f_t，若其 reachability 证明保证相应 M 或 weighted fees，对 ||f_t||² 的能量微分得到指数 decay 加上该 additive floor；**Q-compressed semigroup 不是 Markov，不能假定 L∞ 保持**。真正需要的是实际 Duhamel reachable vectors 的 weighted fees，或单独证明 boundedness。也不能以全径向集中替代 G_H 的有号/weighted 条件能量。

## 3. 与真实固定 h mixed high cancellation 的衔接

真实 ρ_s 不是 μ；直接用 passive Q gap 做 active time propagation 是错误的。现在可以用 actual field G_H 与 actual reached f 明确量化差异。特别是真实 parity 对称基点的 half-density mixed cancellation 后，剩余 reachable Q(df)、Q L_s P(df) 以及 current J terms，可尝试逐个代入第一条（保留 signed cross）而非假设全面相对有界。这里没有声称已得 uniform actual gap；G_H weighted fees、低投影传播、自伴/反对称实际切向和临界源 p,J 的尺度均需独立证明。未新增物理积分、确认封存、Gate D 未通过。
