# 真 parity homotopy 的 endpoint-safe 非微扰上界及 Gaussian detector 指数桥

**严格结构定理，原 physical stationary ± laws / 原 A/B 电影 / fixed h / same detector 不改变，不新增物理数据。** 延续 ACTUAL_STATIONARY_PARITY_RECTANGLE_MATCH_ZH.md。解决 p=1 处 mixed-derivative score 可能奇异和 weighted detector norm 需要高阶 path score 的一部分理论障碍；不声称实际 RG Wilson 系数、signed lower 或 Gate D 已过。

## 1. 参数 p 不必求导：真实平稳路径的 j-only DQM

记 ρ_±=ρ_s(1±d)，原 flux jρ_s(p V_s+V_a)，reference stationary family
 ρ_p=ρ_s(1+p d),
 b_{j,p}=∇logρ_p+j a_p,
 a_p=(p V_s+V_a)/(1+pd).
p∈[−1,1], j∈[−1,1]. 假定原根报告已证明的 stationary Markov diffusion 存在、局部唯一、有限 own energy；每固定 p 下 ρ_p 与 j 无关。时间 T=4h，扩散 convention dX=b dt+√2 dW。完整 latent path law P_{j,p}，同 p 的 j-translation δ drift δ a_p。局部 Girsanov 通过 exit localization/finite own path energies 与双向 nonexplosive uniqueness 给 exact likelihood ratio
 dP_{j+δ,p}/dP_{j,p} = exp[δ S_{j,p}−δ² Q_p/4],
 S_{j,p}=1/2∫ a_p·(dX−b_{j,p}dt)=1/√2∫ a_p dW,
 Q_p=∫₀ᵀ|a_p|²dt.
初始密度不变，因此两方向 KL 都 =δ² T||a_p||²_{ρ_p}/4，score L²=T||a_p||²/2。仅需二阶能量，未假设 Novikov 或 L4（可由 localization 证明 likelihood ratio 真 martingale，不能在无非爆炸或唯一性时直接使用）。

严谨 j-DQM：Jeffreys divergence 满足
 (x−y)log(x/y) ≥4(√x−√y)^2 (x,y>0),
故 ||√L_δ−1||²_2/δ² ≤T||a_p||²/8=||S_{j,p}/2||²_2。
另一方面 exact LR 给 (√L_δ−1)/δ→S_{j,p}/2 a.s.; Fatou + 上界给 norm convergence，再由 a.s. convergence and bounded L² ⇒ weak convergence，得 strong L² convergence。故 bounded detector test derivative exactly E[S_{j,p}Tobs]，无 p-differentiability 提求，无 path L4。KL/TV 线性 δ bound 给 j 上 bounded-test Lipschitz，允许积分端点（j=±1 可用 one-sided）。

## 2. Finite p score 比较，不需要 p→1 mixed derivative

固定 j，P=P_{j,p}, Q=P_{j,0}（均为完整路径 laws）；S_P,S_Q 是在同 coordinate path 的 j-score。H(P,Q)=||√P−√Q||_2（无 1/√2 normalization）。对任意 |Tobs|≤1:
 |E_P[Tobs S_P]−E_Q[Tobs S_Q]|
 ≤ 2H(P,Q) (||S_P||²_{P}+||S_Q||²_Q)^{1/2}+ E_P|S_P−S_Q|.

证明：common dominating path measure 上按 P≥Q 和 P<Q partition，将 difference 分作 (P−Q)Tobs S_P 或 S_Q（取较大 density 的自己的 score），剩余项 min(P,Q)Tobs(S_P−S_Q)。前两项由 |P−Q|≤2√max(P,Q)|√P−√Q| 及 disjoint Cauchy；后一项 min≤P。无一项需要 score 的 cross L² under wrong law。

Under P:
 S_P−S_Q = 1/2∫(a_p−a_0)·(dX−b_{j,p}dt) −1/2∫ a_0·(b_{j,p}−b_{j,0})dt.
因此
 E_P|S_P−S_Q| ≤ √(T/2)||a_p−a_0||_{ρ_p} +(T/2)||a_0||_{ρ_p}||b_{j,p}−b_{j,0}||_{ρ_p}.
No products of stochastic integrals needing L4.

定义 M=V_s−d V_a，G=∇d。Exact finite difference:
 a_p−a_0=p M/(1+pd),
 b_{j,p}−b_{j,0}=p(G+jM)/(1+pd).
Let
 D0=||d||_{ρ_s}, A0=||V_a||_{ρ_s}, A_{0,p}=||V_a||_{ρ_p}, A_p=||a_p||_{ρ_p},
 M_p²=∫ρ_s|M|²/(1+pd), G_p²=∫ρ_s|G|²/(1+pd).
A_{0,p}≤√2 A0 and A_p≤A_{0,p}+|p|M_p.

Girsanov relative actual stationary P to Q includes exact initial mismatch:
 D(P||Q)=D(ρ_p||ρ_s)+T/4 ||b_{j,p}−b_{j,0}||²_{ρ_p}.
D(ρ_p||ρ_s)≤p² D0² since log(1+pd)≤pd, Eρ_s d=0. Thus
 H(P,Q)≤|p| sqrt[D0²+T/4(G_p+|j|M_p)^2].

No singular derivative in p. At p=±1, M,G weighted norms finite explicitly:
 M=(1−d²)(v_++v_-)/2,
 G=(1−d²)(w_+−w_-)/2, w_±=∇logρ_±.
Since (1−d²)/(1+pd)≤2, (1−d²)≤2(1±d),
 M_p² ≤2(E_{ρ_+}|v_+|²+E_{ρ_-}|v_-|²),
 G_p² ≤2(E_{ρ_+}|w_+|²+E_{ρ_-}|w_-|²).
Own finite energies sufficient all p incl actual endpoint. This is genuine endpoint bound, not claiming derivative ∂p exists at1. These crude own-energy uniform bounds establish finiteness, not smallness required RG.

## 3. Exact nonperturbative physical A arrow TV bound

Actual time reversal j→−j at fixed p; A measurement is R-even so A axis p=0 has no arrow for any j. Hence for every bounded latent camera/detector test Tobs,
 Δ_A(1,p)[Tobs]=∫_{−1}¹(∂j P_{j,p}−∂j P_{j,0})[Tobs]dj.
All ingredients above give explicit endpoint-safe upper on TV *mass norm* (sup bounded test):
 ||Δ_A(1,p)||_{TVmass} ≤ |p| ∫_{−1}¹ [
 2√(T/2)√(A_p²+A0²)√(D0²+(T/4)(G_p+|j|M_p)^2)
 +√(T/2) M_p +(T/2) A_{0,p}(G_p+|j| M_p)
 ] dj.
For convenient closed form use sqrt(x²+y²)≤x+y and ∫|j|=1:
 ≤|p|{ 2√(T/2)√(A_p²+A0²)[2D0+√T(G_p+M_p/2)]
 +2√(T/2)M_p+T A_{0,p}(G_p+M_p/2)}.
Original p=1 included. A latent camera measurement map or detector Markov kernel can only reduce this norm.

Conditional RG interpretation: physical matching (not proved here) giving A0=O(J_R), D0,G_p=O(p_R), M_p=O(J_R p_R), fixed engineering/renormalized T, yields ||Δ_A||≤O(|J_R p_R|). Important M is exactly real current asymmetry V_s−dVa — must prove its physical RG smallness, cannot assume it factors automatically. If only own energy finiteness, bound does NOT imply product scaling. B direct j-score (same stationary law at fixed p) yields ||Δ_B||≤2√(T/2)A_p by integrating j, O(J_R) if A_p=O(J_R). Signed nonzero lower or cancellation-free physical matching remains separate.

## 4. Gaussian detector exponent bridge without weighted path–score integrability

Same finite frame and standardized detector positive covariance. Whiten measurements: latent z=Γ^{-1/2} camera-path, Gaussian kernel K_z(y)=(2π)^{-d_obs/2}e^{−|y−z|²/2}; q(y)=∫K_z dQ for reverse latent movie Q. If Q(|z|≤R)≥a>0 then
 q(y)≥a (2π)^{-d_obs/2} e^{−(|y|+R)^2/2}.
By direct Gaussian integration and Young:
 ||K_z||_{L²(q^{-1})}² ≤ a^{-1}2^{d_obs/2} exp(5|z|²+(7/2)R²).
Details: exponent −|y−z|²+(|y|+R)^2/2=−.5|y|²+2y·z−|z|²+R|y|+.5R²; bound linear term ≤.25|y|²+(2|z|+R)^2, 4R|z|≤2|z|²+2R².

Let Δ=P−Q for latent camera path, delta_obs=Δ*K. Minkowski plus |Δ|≤P+Q and Hölder for any fixed 0<θ<1:
 ||delta_obs||_{L²(q^{-1})} ≤ ||Δ||_{TVmass}^{θ}
 [ ∫ (P+Q)(dz) ||K_z||^{1/(1−θ)} ]^{1−θ}.
Therefore observed KL ≤ χ² = norm squared. No weighted j/p path score needed. If finite frame whitened latent quadratic exponential moments of every fixed κ are uniform (or subpower in scale b; fixed κ constants may depend arbitrarily strongly on κ), and compact mass radius R/a uniform (or choose sublog R²), then for every θ<1
 observed KL_A ≤ C_θ |J_R p_R|^{2θ},
 observed KL_B ≤ C_θ |J_R|^{2θ}.
Finite frame tails reduce to one-time camera moment via Hölder and stationarity: E exp(κ Σ_i|z_i|²)≤E exp(n κ |z_0|²), no independence assumption. At fixed finite R, preceding true quartic stationary barrier gives every κ finite, so detector inequality valid, but uniform across R not already proved.

**Exponent squeeze**: Suppose b→∞, positive amplitudes |J_R p_R|=b^{-α+o(1)}, |J_R|=b^{-β+o(1)}, actual signed bounded witnesses lower with b-subpower coefficients ≥c |J_R p_R| and ≥c|J_R| (same detector and time), then Pinsker gives KL lower b^{-2α+o(1)}, b^{-2β+o(1)}. The preceding inequalities for every fixed θ<1 yield exact powers 2α and 2β by θ→1 AFTER liminf/limsup; no uniform θ=1 constant, no L4 path score, no mixed derivative endpoint p=1 necessary. If independent dynamic scaling/time factor included, propagate that fixed normalization; not inferred solely from parity. For target θ_A−θ_B, need actual physical |p_R| power matched to Δ_E−Δ_σ, and lower signed responses. No lower/gap/critical exponent claim here.

This new route substantially weakens technical requirement: unweighted score/TV plus uniform latent detector tails suffice at exponent level; previously proposed uniform exact weighted ∂jp detector norm is not necessary. Actual physical matching, sign and uniform tails still unresolved. No new physical data, original Gate D NOT PASS.
