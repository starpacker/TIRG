# B06 — exact nonvanishing of original finite-drive zero-mode probability current
2026-12-29. Original continuous, interacting M1 at zero field; no change to q, η, cutoff, drive, or noise. **Actual finite-R theorem, not a weak-drive, Gaussian, or frozen-hidden statement.** This is microscopic current, not movie-observable time-arrow or Gate D.

## 1. Nonzero theorem at every finite volume
Let q=∫ψ, η=ψ−q (nonzero Fourier modes), V=R³, D₀=1/V, and G=∫|D_sp η|², A=∫η², C=∫η³. Assume the original finite Fourier ball contains at least one nonzero mode and the actual stationary law has its smooth strictly positive density ρ on all real independent mode coordinates, as in the earlier original-model score analysis (nondegenerate additive noise, confining finite-dimensional drift). The physical backward drift has conservative potential
 U(q,η)=U₀(η)+τq²/2+q⁴/72+q² A/12+q C/18,
 U₀(η)=9G/2+τ A/2+∫η⁴/72.
Here a≠0 is the fixed physical drive, B=(G,B_H(η)) is the active vector; both G and B_H are shift-invariant, including the original spectral projection. Let v=b−D₀∇logρ be the full stationary probability velocity, b=−∇U+aB.

**Claim: v_q cannot vanish identically; if its square is integrable then Eρ v_q²>0.** This holds for any bare τ for which this stationary law exists, including negative τ. It does not require small a.

Proof by contradiction. If v_q=0 μ-a.e., strict positivity and smoothness imply v_q=0 everywhere. Thus
 ∂q logρ=V(−U_q+aG)
 and integrating at fixed η gives
 logρ=−V U+aV qG+ℓ(η).
The hidden current then has the exact affine form
 v_H=w₀(η)−a q∇η G,  w₀=a B_H−D₀∇η ℓ.
Stationary continuity with v_q=0 requires divη(v_H)+v_H·∇η logρ=0 for every q and η. At fixed η this is a polynomial in q, degree at most 3. Divergence term is affine. The quadratic term of ∇η logρ is −V q²∇η A/12. The unique coefficient of q³ is therefore
 **(+aV/12)∇η G·∇η A=(aV/3)G.**
The identity ∇ηG·∇ηA=4G follows from the common real orthonormal Fourier metric. This coefficient is nonzero for every nonzero η because the nonzero-mode quadratic form G is strictly positive. Contradiction. The same proof excludes v_q being identically zero on any open q interval for all η, by integrating locally. If τ is changed, only lower terms change; the coefficient is independent of τ.

This is a genuine effect of the quartic interaction: in a linear model the q²A term would be absent. The result does not simply assert that the full high-dimensional current is nonzero when the active drift is nongradient; it forces the *zero-coordinate component* itself to be nonzero although its conditional mean E(v_q|q) is always exactly zero.

## 2. Quantitative local derivative obstruction (not an L² estimate)
For arbitrary true v_q, at fixed q_* set H(q,η)=∫_{q_*}^q v_q(x,η)dx and choose ℓ(η)=logρ(q_*,η)+V U(q_*,η)−aV q_*G(η).
Then
 logρ=−V U+aV qG−V H+ℓ,
 v_H=w₀−a q∇ηG+∇ηH=V_H0+∇ηH.
Let S_H0=−V∇ηU+aV q∇ηG+∇ηℓ and P₀=divη V_H0+V_H0·S_H0. The unique cubic coefficient of P₀ is again aVG/3. The true continuity equation is P₀+R=0, where all current terms are retained:
 R=∂q v_q+V v_q(b_q−v_q)+Δη H+∇ηH·S_H0−V V_H0·∇ηH−V|∇ηH|².
Hence over original q coordinates with four equally spaced points q_j=q_*+j h (h>0) at any nonzero η,
 **R(q₃)−3R(q₂)+3R(q₁)−R(q₀)=−2aVG h³.**
In particular max_j|R(q_j,η)|≥|a|VG h³/4.
For an explicit local criterion, suppose on this interval (at that η) ε bounds |v_q|, |∂qv_q|, |∇ηv_q|, |Δη v_q|, and M_b, M_s, M_v bound |b_q|, |S_H0|, |V_H0| respectively. Then
 |a|VG h³/4 ≤ ε[1+V M_b+3h(1+M_s+V M_v)]+V(1+9h²)ε².
This follows directly by bounding all six residual terms; contains no hidden assumption of reversible stationary state. Bounds M_s,M_v depend on the actual reference slice ℓ and must be certified if this is used numerically. It is a local derivative obstruction, not a spatial probability lower bound or a uniform critical-scale L² estimate. As h shrinks with typical q it can be very weak. No current Taylor approximation is used.

## Physical consequence and strict limitation
At every nonzero fixed physical drive in the interacting finite model, actual zero-mode stationary circulation cannot have zero L² norm. That excludes an exact conditional zero-current factorization as a means of proving frozen-hidden closure. It leaves open the volume scaling of that current, directional negative norm relevant to B07, true susceptibility and physical criticality at negative τ, and its projection through the *original noisy cameras*. A scalar q marginal is stationary with zero mean current; a projected q movie or a camera movie need not detect this microscopic current. In particular no I_A, I_B or θ bound follows. Gate D OPEN.
