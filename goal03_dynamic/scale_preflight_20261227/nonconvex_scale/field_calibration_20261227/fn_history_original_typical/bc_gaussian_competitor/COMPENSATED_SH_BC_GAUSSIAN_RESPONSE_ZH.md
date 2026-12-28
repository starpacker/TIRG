# b,c 固定 h 的反向检查：静态三角和右曲率同时精确消失，arrow 仍可非零
2026-12-28。仅 Gaussian source-only mathematical fixture，非原 interacting M1 的结论，未作任何真实积分。目的：检验“若原 b,c 曲率中的 SH static mixing 被独立抵消，便足以证明该响应方向没有竞争 J²”这一可能捷径。

采用同一 R3 Fourier sphere, K=9|k|², Gaussian reference Λ=K+1,D=1, h=.004. 物理数学 quadratic source λVλ+J VJ，ε=J；原 b,c 和 hidden e=c−b 组成 K=(18,45,9). 上轮 exact Gaussian static response
 C_3^(1)=(Sprod/D)[λ KΣ−2J(KΣ−Σ K_iΛ_i/ΛΣ)].
选数学 λ/J=161/150，即 77.28/72，使 SH derivative EXACT0；uniform mean field 一阶补偿仍 Wick-order quadratic source (Gaussian mean0)。R3 b+c outside，所以另外高 triad 无。于是 exact bare generator curvature identity 也给 F_bc''(0+)/ε²=0。这个 λ 选择只是反向数学 fixture，不是 user 实际 calibration，不以 arrow 拟合任何 p。

复用 independent Wick/Duhamel rational source code (compensated_sh_bc_response.py)：F_J+λFλ symmetric Fourier coefficient (161/150)(K_i+K_p+K_q)/2−(K_p+K_q). Low OU and all exact rational Wick contractions unchanged, source polynomial mean field compensated first order. 如主 fixture，ε² stabilizing reversible quartic term可保证 bounded generating family without modifying antisymmetric Taylor coefficient at ε². Exponents alternating interval exact. Result:
 μ2(fP0g−gP0f)=−2.7013305446e−6;
 μ1 mixed propagator term=+1.8183667284e−6;
 μ0 two-source term=−1.0485305468e−7;
 **−988/10^9 < F_bc(.004) 的 ε² 系数 < −987/10^9** (signed coefficient).
Exact static_triads_minus,plus = 0, exact F_second_J2=0. Internal signed interval width <4.25e−112. No extrapolation from h→0.

结论：在这个严格 source-only reference 中，即使将**唯一进入 R3 右曲率的 SH 一阶静态源完全抵消**，同一冻结 h 的 b,c power arrow 仍为非零二阶。压低瞬时曲率不等于压低完整有限时间 arrow；其他 directional propagation 或 slope/memory 仍需价格。该 fixture 只否定由单个 static triad/curvature 推断有限 h 抵消的通用逻辑，不证明实际 3D J² 主导，不否定物理独立 p_R 校准。 真实 M1 stiffness/odd source and Mori parity costs 必须分别付。Gate D NOT PASS.
