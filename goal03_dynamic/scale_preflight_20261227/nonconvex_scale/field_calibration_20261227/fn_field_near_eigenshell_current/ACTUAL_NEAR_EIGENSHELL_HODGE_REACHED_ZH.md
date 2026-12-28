# 原 M1 真 reached current: near-eigenshell physical Hodge block 正幂抑制与剩余纯 J²

仅 original physical generator/frozen h=.004，true μ=ρ_s parity midpoint, actual reached tests. No new acquisition. 这里不是 Gaussian dynamics，只使用线性 Fourier Hodge primitive of the actual quadratic active drift b1.

## 1. 物理 curl 与确切参考 primitive

真实 G=∇_X log(ρ_s/μ_pass), d parity, V_a=b1−dG−∇d；因此 curl
 d_ᵆ V_a=d_ᵆ b1−d_ᵆ d ∧ d_ᵆ h_s
（d_ᵆ 表外微分，非 parity symbol）。真实 b1 的 curl 位移三角系数 2g_R(K_j−K_i)∫X e_i e_j (orientation as in prior Hodge). Gaussian reference γ with positive scalar mass m has corresponding linear antisymmetric Fourier primitive, in real conjugate Fourier convention,
 B_{ij}= 2g_R (K_j−K_i)/(K_i+K_j+K_{i−j}+3m) X_{i−j},
 after retention of conjugate mode and consistent basis signs. This follows exact Gaussian Witten algebra of physical polynomial b1; no Gaussian replacement of actual density. Sign convention choose B as antisymmetric matrix with δ_ᵆρ B vector component +Σ_j(∂_j B_{ij}+B_{ij}∂_j logρ), i.e. codifferential on standard 2-form columns; δρ B divergence-free. Choose primitive orientation s.t. b1=∇χ_γ+δγ B (if prior B orientation reversed, replace B→−B throughout; norm results invariant).

Then exact
 δρ_s B=δγ B+B∇log(ρ_s/γ),
 V_a=δρ_s B+Π_sol^{ρ_s}[−B∇log(ρ_s/γ)−dG].
Indeed stationary Va solenoidal, ∇d and ∇χ vanish under projection. Using μ_pass,
 residual =−(B+dI)G−B∇log(μ_pass/γ).
For true reached test W, current pairing therefore splits physical primitive exterior derivative term + true residual projected pairing. For W=u∇v, Hess v cancels against B and 〈δρ_s B,W〉=−E (∂_j u) B_{ij} (∂_i v) (depending orientation; absolute estimates unaffected). No use of global density ratio bounds. Thus any small primitive block bound is not automatically full physical current bound.

## 2. Dimension-free operator price for thin high eigenshell blocks

Let H one band in high momenta K_i≥cR² and spread ΔK≤δ R², constant c>0. On Fourier Hilbert ℓ², M_Y spatial multiplication by retained field Y; P_H restriction. Since K diagonal, exact matrix integral
 B_HH=2g_R∫₀∞ exp(−3mt) exp(−tK_H)
      [P_H M_{exp(−tK)X} P_H,K_H] exp(−tK_H) dt.
Here [M,K]_{ij}=(K_j−K_i)M_{ij}, with M_{ij}=X_{i−j} and real orthogonal form equivalent by unitary Fourier transform. No sharp ball Lp contraction required: heat evolution exp(−tK) on X is full torus heat, preserving original retained support and L∞ contractive. Subtract center of K_H band, giving
 ||[P_H M_Y P_H,K_H]||op ≤ ΔK||Y||∞.
Hence
 **||B_HH||op ≤ (2|g_R| ΔK)/(2cR²+3m) ||X||∞ ≤ C|g_R| δ||X||∞.**
If high set is partitioned into disjoint such bands H_j, block diagonal B_near=⊕ B_Hj,Hj has same bound (max over j), no count of shells. Exact eigenshell B_HH=0. No claim about inter-band off-block terms.

Original physical scale X=√R ψ, g_R=O(R^-1/2); normalized spatial Q4=∫ψ⁴ with all fixed active moments obtained previously. Smooth band-extension Nikol'skii on original Fourier support yields ||ψ||∞≤C R^(3/4)Q4^(1/4), with no need for Lp sharp cutoff bound. On actual typical localization Q4≤R^η this gives
 **||B_near||op ≤ C δ R^(3/4+η/4).**
Natural high annular bands of radial index width O(1) (ΔK=O(R), δ=O(R^-1)) therefore have **O(R^-1/4+η/4)** actual core relative Hodge factor, for any fixed η>0 (choose η<1). Partition is only a mathematical Fourier decomposition, not camera/model/experimental change.

For actual bounded f,g in L_s form domain, D_t actual density insertion already proved homogeneous energy smoothing, ∫ EΓ(D_t f)≤C h E(f), P_tg true Markov energy ≤||g||²/2 (and ≤h E(g)). Thus
 |∫ E χ_core ∇D_{h-t} f · B_near ∇P_tg|
 ≤ C δ R^(3/4+η/4) D^-1 (∫EΓ(D_s f))^1/2 (∫EΓ(P_tg))^1/2.
On tail Q4>R^η, B polynomially bounded by Q4^(1/4) R^(3/4), and actual true reached gradient energies of both arms have arbitrary power tail with polynomial field weights (dyadic extension of D_t FD localization and Markov). Cauchy therefore pays tail O(R^-K) for any fixed K when actual f/g norms/energies polynomial. This is a real positive-power attenuation of one physical high–high near-eigenshell primitive contribution in actual density, not only static reference trace. Fixed physical h unchanged.

## 3. Why no full pure J² cancellation follows

Far intershell matrix entries are not small by high stiffness: e.g. collinear retained i=(R,0,0),j=(1,0,0), i−j retained, K_i−K_j≈9R² and denominator≈18R²+3m. For bounded m/R² this ratio is order one, so coefficient O(g_R), not an extra inverse R factor. This is a physical high/low triad of the original quadratic vertex, not a fabricated matrix. With both i,j high but separated radial scales, ratio similarly O(1). Small same-shell curl alone does not control these.

Furthermore true same-shell curl has −∇d∧G term, unconstrained even when bare b1 shell curl vanishes. For actual primitive decomposition above, B∇log(μ_pass/γ) is true quartic/linear interacting score; cannot drop as a Gaussian error. The remaining −(B+dI)G includes actual parity source. All actual G tails paid previously, but their typical core norm and signed overlap with physical reached projection are not small merely by Q4 tails. No independent pointwise active Hodge inverse or actual high conditional current gap established.

At mixed corner the actual W contains D_t f (odd density insertion) and P_tg even. False symmetry argument would set all pure-J² contributions zero from same-shell bare curl; parity allows their product and actual intershell and residual terms above survive. Earlier compensated Gaussian finite-gap stress (static cancellation but nonzero .004 coefficient) corroborates why no algebraic global cancellation from static matching alone. This does not assert actual fixed-drive J² nonzero or disprove Jp dominance; it identifies precisely unpriced physical terms. A quantitative directional estimate of wide intershell gradient pairing or residual projected source (independent physical p calibration) still needed.

Gate D remains NOT PASS, no new physical integration.
