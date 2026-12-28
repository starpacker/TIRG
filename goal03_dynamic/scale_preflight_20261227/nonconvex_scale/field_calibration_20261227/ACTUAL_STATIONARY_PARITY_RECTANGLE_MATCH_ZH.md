# 原 finite-drive 的 exact stationary J×p rectangle：真正 projected mixed coefficient 的计算定义
继续真实 parity separation (ρ_s,d,V_s,V_a)。这里构造仅数学 homotopy，(1,1) **精确等于原实际物理 drive**；不是另购样本，不改相机、冻结 .004 帧距或 gate。j,p 是无量纲 interpolation multipliers，不是已经认证的 RG eigen amplitudes。

## 1. 固定真 stationary 的合法 two-jet family
对 j,p∈[0,1] 和 σ=±，
 ρ_(p,σ)=ρ_s(1+σ p d),
 v_(j,p,σ)=j(p V_s+σ V_a)/(1+σ p d),
 b_(j,p,σ)=∇logρ_(p,σ)+v_(j,p,σ).
因为 V_s,V_a 对 ρ_s 无散，每个 reference 的真 stationary flux =jρ_s(p V_s+σV_a)。在 (1,1) 精确恢复原 physical ± stationary path。j=0 reversible；p=0 时 stationary even ρ_s、相反 odd current，A 整部电影 reversible exactly at arbitrary j。R 交换 ±，原 A measurement R-even，±观察 law 相同。

合法性不依赖全场 smallness。令 a=(1+p)/2,b=(1−p)/2, ρ_(p,+)=aρ_++bρ_−；物理 reference drift 是 posterior convex mixture
 b_(j,p,+) = [aρ_+(w_++j v_+)+bρ_−(w_−−j v_−)]/(aρ_++bρ_−).
已有 true drift/Fisher L² 由 Jensen 给 finite，甚至对 j,p 紧盒 uniform integrability in own stationary measures。局部 smooth positivity + stationary Fokker–Planck lift 给合法 nonexplosive stationary family。p→1 端点也未假设 global d bounded away1：在 true ρ_+ 下差 drift=posterior β(b_(j,−)^rev−b_(j,+)), β=bρ_−/(aρ_++bρ_−)，有 pointwise ρ_+β²≤(b/4a)ρ_−，own term dominated convergence；initial entropy D(ρ_+||ρ_(p,+))≤−log a→0。局部 Girsanov + finite integrals 给 true finite horizon TV continuity（对每一 j），不是无根据交换极限。weighted detector kernel 的 endpoint norm integrability 仍单独待证。

## 2. Actual exact derivative directions（含 initial state 与 mixed generator）
对 p<1（denominator uniformly positive for fixed p；near1 另做 localization），
 ∂j b=(p V_s+σ V_a)/(1+σpd),
 ∂p b=[σ∇d+j(V_s−d V_a)]/(1+σpd)^2,
 **∂j∂p b=(V_s−d V_a)/(1+σpd)^2**.
initial ∂p logρ=σ d/(1+σpd), ∂j logρ=0。注意 ∂jp b 不为0，不能遗漏此 physical mixed two-jet 或当 pure coordinate commutator。
对 bounded detector test 可用 localized semigroup Duhamel；在 true path family differentiable/integrable 的域，Itô path scores
 S_j=(1/sqrt2)∫ ∂j b·dW,
 S_p=σ d(X0)/(1+σp d(X0))+(1/sqrt2)∫∂p b·dW,
 S_jp (RN mixed derivative divided current density)
 =S_j S_p+(1/sqrt2)∫∂jp b·dW−(1/2)∫∂j b·∂p b dt.
这是数学 reference over actual smooth stationary coordinates，保留 initial term, cross term, mixed generator，noise 未改变。近 p=1 更高矩与 differentiated path L¹ integrability 不自动从 own drift L² 推得；可先 stop/localize，严格付 removal fee。

## 3. true A signed measure 的 rectangle identity，无 pure J² 猜测
令 Δ_A(j,p)=ν_(j,p)−Θν_(j,p) 为原 A movie (latent low coordinates或 detector-visible) signed arrow measure。由于整幅电影轴 cancellation，Δ_A(j,0)=Δ_A(0,p)=0 exact。无论 differentiability，任一 partition 的 exact mixed finite difference telescope 都给
 Δ_A(1,1)=Σ_[i,k] [Δ(j_i,p_k)−Δ(j_(i−1),p_k)−Δ(j_i,p_(k−1))+Δ(j_(i−1),p_(k−1))].
若在相关 weighted signed norm 中可积分地 mixed differentiable，等价
 **Δ_A(original)=∫₀¹∫₀¹ ∂j∂p Δ_A(j,p) dj dp**.
这是 nonperturbative physical parity rectangle；pure odd J axis 的任意幂（包括可能更慢的 J²）严格不贡献 A arrow。它比用原物理弱 Taylor 判定 general fixed drive 更强，但只对该 exact homotopy decomposition，不是 Ising RG eigenvalue 的证明。
与原真实 B（no parity-invisible J-axis）比较，可直接以 bounded test/positive Gaussian detector kernel 做 paired certification:
* true physical renormalized J_R,p_R 由 matched operator projection（含 field-calibration Schur complement）独立定义；
* uniform weighted signed detector-norm bound for integrated ∂j∂p Δ_A ≤C |J_R p_R|（可用 rectangle sums 保守付款，保留 signed cancellation 更佳），和同一实际测试的 integrated signed nonzero lower ≥c|J_Rp_R|；
* B 的对应真实 signed bound/lower ∼|J_R|；
* 真 time normalization 与 denominator/tail uniform。
方可由 bounded/Pinsker 与 χ² kernel 给 full KL 的 exact exponent ratio，不需 DQM，不假设 all-field path score small。迄今 finite R 非零与 pure parity proof 已得，但这些实际混合投影上/下统一归一化仍未付款。

本页借用 mathematical path parameters 以明确待计算量，绝未把 plug-in j,p 的数值 1 称作实际物理 p/J Wilson coefficient。无新采样，Gate D NOT PASS。

## 4. 更强的 exact parity：两参数分别奇
用 plus branch 将参数扩至 j,p∈[−1,1]：同一 ρ_s(1+pd)，flux jρ_s(pV_s+V_a)。实际 time reversal 是 j→−j、p固定；R conjugacy 将 (j,p)→(−j,−p)。原 A detector R-even，因此
 P_A(j,p)=P_A(−j,−p),  ΘP_A(j,p)=P_A(−j,p)=P_A(j,−p).
故 arrow Δ_A(j,p) 对 j 和 p **分别严格奇**（all magnitudes）。任何合法局部 analytic expansion 只含 odd×odd monomials，单独 J² 在这个 actual-derived parity homotopy 中严格不允许，不是把未知 generic RG direction 偷当纯 J。若 mixed derivative 可积分，则 Δ_A(1,1)=½∫_{−1}¹∫_{−1}¹ ∂j∂p P_A dj dp。这里 p-direction 同时含真实 d,V_s，未经物理 Wilson coefficient 匹配不能等同 λ，也不能由该 parity 单独宣称 critical exponent。
