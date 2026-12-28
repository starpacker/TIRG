# 实际可见单模尾射线的无限 cutoff 极限：cube-root minimizer 与归一化 Hessian 退化

2026-12-28；同一 actual physical Galerkin quartic U4=u_R∫φ⁴/24，原 B a=(1,0,0),b=(1,1,0),c=(2,1,0)（共轭不变）固定 visible 约束，三实空间 torus，normalized volume。纯数学，零物理积分。补充 e3db2b1 的 R3/R4 finite-box λ/J static tail rank。以下是 hidden quartic minimizer 的真正尺度限制，不是原 physical stationary time gap 反例，也不是已经证明 tail rank 在 R≥5 退化。

## 1. 对任意原 fixed primitive visible ray 的 exact finite-R odd harmonic reduction

固定 k=a,b,c 中任意一个，e_k=√2 cos(k·x)，要求 P_vis φ=e_k（其正弦、另外两 pair 均为0）。在有限 spherical Fourier ball W_R 最小化 ∫φ⁴，strict convex coercive on affine constraint，unique f_R。任意 subgroup translation k·δ=0 mod2π 保持完整 visible constraints & energy；故 f_R invariant, Fourier support ⊂ℤ k（primitive k；亦可由 annhilator lattice 直接证）。空间 inversion 保持 cosine constraint ⇒ f_R 为偶 cosine。平移 k·δ=π 并同时 field sign flip 保持约束 ⇒ 仅 odd harmonics of k。其它 visible k′非 collinear，约束自动0。令 θ=k·x, N=floor(R/|k|)，则 reduced 1D problem degree≤N, cosine odd, ⟨f_R,e⟩=1, e(θ)=√2cosθ; R→∞ 即 N→∞固定 k。u_R factor 不改变 minimizer。

无限 L4 问题的唯一 Hölder equality minimizer:
 f∞(θ)=c sgn(e)|e|^(1/3),   c=(∫|e|^(4/3))^-1.
归一 ⟨f∞,e⟩=1, f∞³=c³ e, 所有其它可见约束仍0。实际 finite minimizer Euler G(f_R)=(u_R/6)P_R f_R³=γ_R e，只在 visible k direction，有 γ_R proportional u_R >0；once 3k retained, pure e_k itself not minimizer (e³ contains 3k, hidden first variation nonzero), so G no longer parallel full state f_R。旧 pure-ray Sylvester algebra 不能沿用。实际 χ3 transport 沿 G-gradient flow，而初始 G 只有 visible derivative，并非与 graph ray f_R 同方向。

## 2. 可行 normalized approximation 与严格 quartic Bregman 界

f∞ Hölder exponent1/3 periodic。取 standard Fejér (positive polynomial approximation, or Jackson) convolution σ_N f∞ with degree N (choose kernel order N+1). Kernel bounds ≤C N near0, ≤C/(N θ²) away0 ⇒ convolution error sup≤C N^-1/3 via ∫dist^1/3 kernel. Preserves inversion and half-period antisym. Its fundamental cosine factor is N/(N+1); multiply (N+1)/N exactly restore ⟨f,e⟩=1, other visible remain0. Hence actual feasible g_N with ||g_N−f∞||∞=O(N^-1/3).

Pointwise quartic remainder identity
 x⁴−y⁴−4y³(x−y)=(x−y)²(x²+2xy+3y²)
 ≥ (x²−y²)², and ≥(1/3)|x−y|⁴ (complete square in y/δ).
The first variation term integrates zero for any feasible f because f∞³=c³e and fundamental fixed. Apply feasible g_N and actual minimization:
 0≤∫f_R⁴−∫f∞⁴≤∫g_N⁴−∫f∞⁴=O(N^-2/3)
 (uniform bounded f∞ and sup approximation).
Thus exact rates ||f_R²−f∞²||₂=O(N^-1/3), ||f_R−f∞||₄=O(N^-1/6), in particular actual unique minimizer convergence. No sampling or assumption about full steady density used.

## 3. True normalized hidden quartic Hessian degenerates

H=D² U4(f_R)=(u_R/2)P_R f_R² P_R (as quadratic form). Use hidden transverse carrier e_l=√2 cos(l·x) with l=(0,0,1); all B modes planar z=0, and k planar. For nodal θ0=π/2, w_m=e_l times normalized real Dirichlet bump D_m(θ−θ0)=Σ_{|n|≤m}e^(in(θ−θ0))/√(2m+1). Real, L2 norm1 by product torus, frequencies (n k±l) all hidden and retained for m≪N. No visible leakage. |D_m|² normalized Fejér-like kernel with moment dist^a O(m^-a) for 0<a<1 from same estimate above. f∞²≤C dist(θ,θ0)^(2/3), hence ∫ f∞² w_m²≤C m^-2/3. Also ||w_m||₄²≤C m^.5 (L2 norm1, sup O(√m)).
Then
 λ_min(H_hh/u_R)≤½∫f_R² w_m²
 ≤C[m^-2/3+||f_R²−f∞²||₂ ||w_m||₄²]
 ≤C[m^-2/3+N^-1/3 m^.5].
Choose m=floor N^(2/7) ⇒ **λ_min(H_hh/u_R)≤C N^-4/21**, N∼R/|k|. Every finite R Hessian positive (nonzero trig polynomial f_R cannot annihilate a nonzero w on set of full measure), but no uniform normalized quartic gap. This is only normalized U4 hidden Hessian, NOT uniform actual time drift gap counterexample. u_R=R/3 means bare H_hh upper on min eigen may still grow like R^(17/21); actual K,r,active drift and stochastic conditional gap are different. Tail t⁴ normalization adds further t² Hessian. Do not infer real conditional relaxation collapse from this deterministic normalized result.

## 4. Actual tangent derivatives diverge in ordinary L², while visible multiplier matrix finite

For full finite visible constraints e_i (cos/sin of a,b,c), infinite L4 minimizer general form f=cbrt ℓ with ℓ in visible span (convex dual of ∫f⁴/4). At pure k, ℓ=f∞³=c³ e_k has simple nodal surfaces. Map ℓ→P_vis f has derivative J_ij=(1/3)∫e_i e_j |ℓ|^-2/3, integrable across simple zeros (exponent2/3), SPD since weight positive a.e. and basis independent. For any pure k=a,b,c, transverse other modes are separate cosets modulo 2k in signed Fourier (a+b=c has coefficient ±1), so at pure ray this weighted matrix decouples transverse a,b,c (also sine/cos by inversion). For perturbation v equal to one transverse visible unit cosine/sine, continuum tangent w∞ = (1/3)|ℓ|^-2/3 δℓ, δℓ proportional same transverse mode, not in ordinary L²: on nodal surface transverse mode nonzero on positive measure, normal singularity square |s|^-4/3. However weighted energy ∫f∞² w∞² finite.

Rigorous finite R tangent divergence without assuming differentiation of f_R limit: let w_R be finite graph tangent minimizing ∫f_R² w² subject P_vis w=v. This is actual Hessian graph derivative (fixed visible perturbation, unique finite Hessian). Continuum weighted space L²(f∞²) has continuous visible constraint functionals because ∫e_i²/f∞² finite; unique minimum is w*=f∞^-2 times linear combo e_i, exactly above w∞. Smooth/trig polynomial functions dense in this weighted space (finite nonnegative a.e. positive weight), can correct projected visible constraints by adding fixed visible modes; hence fixed-degree feasible polynomial recovery sequences approach weighted minimum. For every fixed recovery polynomial w, f_R²→f∞² L2 gives energy convergence, so limsup finite minimizer energy≤continuum minimum.
Assume bounded ordinary L2 subsequence of w_R, get weak w satisfying visible constraints. Products f_R w_R uniformly L2 from optimal energy; their weak limit identifies f∞w (pair bounded tests, f_R→f∞ L2 and w_R L2 bounded). Lower semicont energy and recovery force w=w∞ by uniqueness. Contradiction w∞ not L². Hence **||w_R||₂→∞** for each transverse visible direction, despite finite visible multiplier matrix. This reinforces lack of naive uniform graph Hessian inverse control in tail Taylor; does NOT establish that a signed λ/J matrix entry diverges, as its specific contraction can cancel.

## 5. λ tail potential itself and actual finite rank caveat

Vλ=∇Fλ, Fλ=∫φ|∇φ|², so homogeneous χ3λ=Fλ exactly (transport potential satisfaction). At pure finite ray symmetry Fλ(f_R)=0. At continuum f=cbrtℓ with simple nodal set, integrand f|∇f|²=(1/9)|∇ℓ|²/ℓ, nonabsolute logarithmic divergence on each side; cannot simply substitute continuum minimizer in λ coefficient. Natural symmetric level-set PV:
 PV Fλ(cbrtℓ)=−(1/9)∫ Δℓ log|ℓ|
 follows IBP on |ℓ|>ε, logε boundary flux difference O(ε logε) by regular nodal level sets. This finite PV is not proof Galerkin Fλ(f_R) or its visible derivatives converge to it. J transport harder: needs actual quartic gradient flow, not pure ray Euler. R5/6 pure c still under 3c cutoff while pure b no longer, but a second independent c-ray higher derivative or true nonradial minimizer transport would be needed to extend finite determinant. No large numerical solve here.

Thus prior R3/R4 true B density all-tail rank remains valid; exact odd-harmonic minimizer and normalized Hessian/tangent degeneracy prove a concrete obstacle to simply extrapolating that tail method uniformly. They do not prove rank disappears or physical flow gap closes. In addition extreme tail witness probabilities and physical eigenfield matching remain independent. No uniform actual typical-field p_R or K_*²/(1+B*) result, no Gate D PASS, zero new physical integrations.
