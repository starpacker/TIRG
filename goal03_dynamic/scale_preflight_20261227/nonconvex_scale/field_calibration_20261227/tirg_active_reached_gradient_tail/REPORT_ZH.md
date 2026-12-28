# 真实际 reached 梯度的超多项式尾部截断：不要求全局 Hessian / 高阶 score

原实际 parity ρ_s at steady, reversible L_s in engineering X coordinates diffusion D=1 (ψ=X/√R, D_eng,ψ=1/R). 上一步已严格证明 true active normalized Q4=∫ψ⁴ 的每个固定阶矩 uniform. 下面得到
**实际 bounded Markov-reached 梯度能量可以在 Q4≤R^ε 截断，代价任意固定逆幂**。这不保证低频空间方向，不误用 Q-compressed L∞ contractivity。数学 cutoff 并非物理实验筛选。

## 1. 实际 reversible semigroup true energy, not global Hessian

令 u_t=P_t^{L_s} f, ||f||∞≤M, 所以真实 Markov ||u_t||∞≤M。任意非负 w，先在 smooth cutoff 下以真实 ρ_s symmetry integration by parts:
 d/dt Eρ_s[w u_t²] = −2 Eρ_s[w||∇_X u_t||²+u_t∇_X w·∇_X u_t].
由 Young
 ∫₀^h E[w||∇u_t||²] dt ≤ M² E w + h M² E[||∇w||²/w].
在 w=0 处约定 ratio=0 if w=square cutoff；无漂移 Hess、无 unconditional full-system gap。若 initial f bounded non-H1, t>0 smoothing+limit 即可。

取 w=χ(Q4/B)^2, smooth χ=0 below 1/2, χ=1 above 1, bounded derivative；B=R^ε (固定ε>0)。归一化 ψ derivative ||∇_ψ Q4||²=16||Pψ³||²≤16 N Z Q4（pointwise |ψ|∞≤√(2N Z)，常数 2 可保留）。engineering ∇_X=∇_ψ/√R，N/R=O(R²), Z≤Q4^1/2：
 ||∇_X w||²/w ≤ C R² B^{-2} Q4^{3/2} 1_{Q4≥B/2}.
由 actual all Q4 moments，对每个 K 任意取高但固定 m，Markov 给 E w+E||∇w||²/w=O_{ε,K}(R^{-K}). 因而 
 **∫₀^h E_{ρ_s} [1_{Q4>B}||∇_X P_t f||²]dt ≤ C_{ε,K,h} M² R^{-K}.**
若 f 依赖 R，保留实际 M_R。对于真实 bounded reached forward path conditional likelihood 可用其有界 Markov steps；跨 frame multiplication 的梯度费用须另加入 detector derivative，不能直接把 Q compressed evolution 当 Markov。

## 2. 真 stationary parity d 的尾部梯度

实际两 partner drift b0±b1, true currents V_s,V_a obey divρ_s V_s=divρ_s V_a=0, engineering
 V_a=d V_s+(1−d²)b1−∇d.
对 w d 测试并利用 Vs solenoidality，
 **E w||∇d||² = E w(1−d²)b1·∇d + E (d V_a−d² V_s/2)·∇w.**
所以 
 E w||∇d||² ≤ E w |b1|² + 2(||V_a||₂+0.5||V_s||₂)||∇w||₂.
所有 norm 真 ρ_s；已知有限 R tails/cutoff 使 IBP 合法。原 normalized physical b1_ψ= g̃ P|∇′ψ|² (+ bounded field)；engineering X drift乘 R^(5/2), uniform Bernstein 给
 |b1_X|²≤C R^5(1+Q4).
实际 true stationary v_± 是 b1（或 −b1）到其 own ρ± solenoidal subspace 的投影，因为 passive drift gradient；所以 ||v_±||²_{ρ±}≤Eρ±|b1|², 由 Jensen ||V_a||₂²+||V_s||₂²≤ average const E|b1|²=O(R^5).
其实 Va,Vs 各 ≤√average；这里不需 tighter constant。w tail 的 E w|b1|²≤R^5 E[1_{Q4>B/2} C(1+Q4)]=O(R^-K) 对任意 K（选足够高 fixed moment）。∇w tail L² 同理。得到
 **Eρ_s[1_{Q4>B}||∇_X d||²]≤C_{ε,K}R^{-K}.**
因此真实 product d P_t f 的 gradient tail 经 |d|≤1、|P_tf|≤M、product inequality 也为 O(R^-K) integrated t. 这是对真 parity 梯度达到方向的 uniform tail 控制，即使 global ∇d energy 本来可能 O(R^5)。不是声称 global source small。

## 3. 作用于实际 conditional transport W 的权重

已证 pointwise |W_v|²≤C||E_v||∞²(1+Z+Q4(x)), 且选择 safe rectangular L 时 Q4(x)≤C Q4(full)。故在 Q4≤B 上，权重≤C(1+B)=R^ε；真实 f_t 与 d f_t 的梯度加权 tail 也可通过 dyadic B2^j 和同一 energy proof（高阶矩选择）支付任意逆幂。因此：
 **∫ E[(1+Z+Q4(x))^k ||∇_X u_t||²]dt ≤ R^{kε} ∫E||∇u_t||²dt + O_{k,ε,K}(M²R^-K)**
及 d product 的相应式（右端保留其 actual global energy）。ε 任意固定，且可选择各阶 moment → 对 polynomially scaled energy 上界只付可任意小的附加幂。该结论对真正 bounded reached tests，不是 arbitrary low q。把 W 的 moment weight 付掉后，仍要解决 v=∇P_s(df) 的 spatial L4 / transport shape（conditional score G projected）及真实 signed current。没有把 ‖G_H‖_2 global polynomial bound 当 Jp，time arrow 未通过。

以上使用 original actual ρ, fixed h, no new integration; Gate D remains NOT PASS.

## 4. 真 parity gradient G 的尾部也可付：不需要 R-uniform pointwise log-density

上面 d、实际 reached 梯度已 localized。现在补上 G=∇_X h_s, h_s=log(ρ_s/μ) 的尾部。目标不是证明 G 总 norm 小，而是证明**其落在 Q4>R^ε 的能量超多项式小**，使联合 W weights 不再产生真实额外幂次。

### 4.1 真 h_s 任意 fixed 阶矩的多项式上界

原有 G=P_grad^{ρ_s}(d b1)，故 E|G|²≤E|b1|²=O(R⁵)。实际 ρ_s 的 ordinary density Fisher
 I(ρ_s)=E|∇_X logρ_s|²≤2E|G|²+2E|∇_X(VU)|².
∇_X(VU)=R^{5/2}∇_ψU, ||∇_ψU||²≤C(Z+||Pψ³||²) 并 ||Pψ³||²≤C N Z Q4。由已证所有 Q4 moments, I(ρ_s)=O(R⁸)（只需 polynomial）。N=O(R³) real coords，N≥3。

Euclidean Sobolev (dimension N) 应用 √ρ_s 得 
 (∫ρ_s^q)^{1/q}≤C I(ρ_s), q=N/(N−2).
这里可取不随 N 爆炸的粗常数：W^{1,1} Sobolev 由 coordinate integration+Loomis–Whitney gives ||u||_{N/(N−1)}≤∏||∂_i u||₁^{1/N}≤||∇u||₁，再代 u=|√ρ|^{2(N−1)/(N−2)} 与 Cauchy，指数系数≤4，得到 C≤16 (normalization constants harmless)。于是
 Eρ e^{(q−1)(logρ)_+}≤1+∫ρ^q≤poly(R)
 and each fixed moment Eρ[(logρ)_+^m]≤C_m (q−1)^−m(1+∫ρ^q)=poly_m(R).
对于负 log，任选标准 N 维 Gaussian q0，Pρ[log(q0/ρ)>t]≤e^-t；因此 Eρ[(-logρ)_+^m]≤C_m(1+Eρ|log q0|^m)=poly_m(R)，因为 |X|²=R Z and N=O(R³).

被动 engineering potential U_eng=VU physical normalized, true Eρ|U_eng|^m≤poly_m(R) by Q4 and Z moments。被动 normalization log Z_mu is polynomial in R: U_eng≥cR||X||⁴−C R³≥||X||²−C′R³ yields upper bound log Z_mu≤C′R³+(N/2)logπ. Lower integrate cube |X_i|≤1/√N (||X||≤1), on this cube U_eng uniformly bounded by polynomial R (quadratic K~R², quartic Bernstein N times etc), cube volume (2/√N)^N. Thus |log Z_mu|=poly(R).
Consequence:
 **Eρ_s|h_s|^m≤poly_m(R), any fixed m.**
No uniform pointwise log-score constant imported from finite-R tails. Logs are dimensionless density ratios in the same engineering coordinate measure; density entropy estimates used only to bound ratio.

### 4.2 Tail G energy

True mixture Vs=d b1−G, divρ_s Vs=0. Test with w h_s (cutoffs): 
 E w ||G||² = E w d b1·G + E h_s Vs·∇w
 ≤ 1/2 E w ||G||²+1/2 E w |b1|²+||Vs||₂ ||h_s∇w||₂.
h_s log moments polynomial by §4.1; ∇w tail moments any fixed p order superpoly from actual Q4 and engineering N/R bound. Hölder ∥h_s∇w∥₂≤∥h_s∥₄ ∥∇w∥₄; choose high fixed Q4 moment to absorb any polynomial factors. Vs global O(R^(5/2)); first tail b1 term also superpoly. Smooth truncation in h_s and radial compact cutoff justified by these moments and true global Fisher, keeping boundary terms going to zero.

Thus **Eρ_s[1_{Q4>R^ε}||G||²]≤C_{ε,K}R^{-K} for each fixed ε,K>0.** Together §2–3, weighted transport ‖W_v‖² polynomial in Q4 can be cut at subpower cost for actual G,d and actual bounded Markov-reached gradient energies. This removes the previously required independent higher G moments for such polynomial radial weights: not a general G L^p bound and not valid if v has arbitrary unpriced correlation; it pays the field amplitude weights only. Real signed low/high current directional projection remains required; Gate D not passed.
