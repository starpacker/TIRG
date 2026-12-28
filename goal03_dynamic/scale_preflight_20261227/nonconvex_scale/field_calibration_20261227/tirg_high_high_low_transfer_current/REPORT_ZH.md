# 真实 reached Hodge primitive：高—高低动量 transfer 的严格正幂压制（跨近同壳）

原二次主动漂移的 algebraic Gaussian-reference antisymmetric B primitive 如独立封存:
 B_ij = 2g_R (K_j−K_i)/(K_i+K_j+K_{i−j}+3m) X_{i−j}.
符号约定按前报告；使用真实原 K=9|k|² cutoff, m fixed bounded as in chosen algebra reference (high denominator>0). 这不是 Gaussian dynamics assumption；B 与真实 Va 的 difference 仍含 actual weighted score corrections，不得忘记。先前仅 near-eigenshell block ΔK=O(R) 给 O(R^-1/4+ε)。下面直接考虑低 momentum transfer k=i−j，可跨多径向 bands，在原实际 Q4 controls 下给更强。

## 1. 高—高 low transfer operator norm

令 H projection 到 K_i≥cR²，取 transfer cutoff L=R^α with 0≤α<1，取 smooth real symmetric χ(k/L) support |k|≤CL, χ=1 for |k|≤L。用平滑切片分解 B 的 transfer field X^(low)=χ(k/L)X_k；其余 B^(rest) 按实际 algebraic difference 保留，未改变物理模型。
精确 heat representation
 B_HH^(low) = 2g_R ∫₀∞ e^{-3mt} e^{-tK_H} P_H [M_{e^{-tK}X^(low)}, K]P_H e^{-tK_H} dt.
采用 K=-9Δ commutator (constant 9 folded):
 [M_f,K]u=9(2∇f·∇u+(Δf)u).
高 retained modes |i|≤R, hence ||∇u||₂≤R ||u||₂。低 transfer field satisfies
 ||∇ e^{-tK}X^(low)||∞≤C L ||e^{-tK}X^(low)||∞,
 ||Δ e^{-tK}X^(low)||∞≤C L²||e^{-tK}X^(low)||∞.
Smooth Fourier multiplier uniform L4, Nikolskii low band L4→∞ cost L^{3/4}, true full spatial heat L∞ contracts:
 ||e^{-tK}X^(low)||∞≤C L^{3/4}||X||₄.
可用 smooth cutoff convolution proof (periodized inverse Fourier Schwartz)；constant independent R,L,t. Thus 
 ||P_H[M_f,K]P_H||op≤C(RL+L²)L^{3/4}||X||₄≤C R L^{7/4}||X||₄.
Integrate high heat factors e^{-2cR² t} and bounded m:
 **||B_HH^(low)||op≤C|g_R| ||X||₄ L^{7/4}/R ≤ C ||ψ||₄ R^{-1+(7/4)α}.**
Original physical ψ=X/√R, g_R√R bounded; true active EQ4^m uniform, so for each fixed p, B low transfer L^p norm ≤C_p R^{-1+7α/4}. Typical Q4≤R^ε => sup ≤C R^{-1+7α/4+ε/4}. For α<4/7 positive exponent; fixed transfer L=O(1) gives R^{-1+ε/4}, stronger than near-shell full-field estimate. This covers arbitrary high i,j with low transfer, not only a fixed prechosen band.

## 2. 真 reached antisymmetric bilinear price

For high pieces of true actual reached ∇u,∇v, Hodge primitive form ∫∇u^T B_HH^(low)∇v. On Q4≤R^ε relative energy resolves R^{-1+7α/4+ε/4}; tail estimate by field-amplitude weighted actual P_t and D_t energy localization (polynomial B norm; all-time integrated bound already checked). For initial f/g bounded camera tests, true one-frame mixed time pairs with u=D_{h-t} f,v=P_tg have energy paid, near endpoints H¹ initial condition if needed. No relative current global EPR substituted. This gives a strict actual reached bound on this primitive high–high projected transfer term.

## 3. Remaining off-block and actual score

As original full Va differs by actual density conjugation, −(B+dI)G−B∇log(μ_pass/γ), and only after actual solenoidal projection; we price B primitive only. Also complement B^(rest) with transfer |k|≥L (including far cross radial blocks and a high/low pair) not small by this argument; one high, one low can have denominator O(R²) but commutator fraction O(1). Note low-transfer positive exponent doesn't automatically sum to full cross-high: at k comparable to R α=1 our bound loses positive power and earlier algebraic triad obstruction exactly occurs. To complete Gate D must treat high transfer with actual signed source/physical cancellation or show high receiver gradient lacks such reachability, and prove actual density score residual relative scale. No pure J² exclusion from this alone. No physical integrations and unchanged original protocol/gate.
