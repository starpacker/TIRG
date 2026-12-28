# Actual conditional passive thermal curvature: lower O(shell density) without Gaussian or spatial sup

Original physical normalization ψ=X/√R, V=R³, D_phys=1/V, actual quartic ũ>0 and safe high Fourier shell H (retained conjugate pairs), a_H=K′_H+r̃ between cI and C I, c>0. Low background x arbitrary with ||x||₄≤M; no assumption P_H x³=0 or fixed slow support. Conditional true ν_x, ψ=x+y, n=N_H/V bounded. This is true full passive conditional law, not fixed active model or new physical experiment. Low vector v is deterministic at fixed x, normalized ||e_v||₂=1, with ||e_v||₄²≤C_v (in particular fixed camera directions or finite linear combinations). Goal actual static curvature beyond prior Prékopa a_L lower, relevant to physical mass normalization; not a full next-shell gap or signed time arrow.

## 1. Local positive Schur remainder with no field supremum

Actual conditional BL for F_v=∂_v U and B=(ũ/2)P M_{ψ²}P:
 Hess U_eff[v,v]−v·a_L v
 ≥ Eν[v·B_LL v−(B_HL v)^T(a_H+B_HH)⁻¹ B_HL v].
The bracket is inf over high w of w·a_H w+(ũ/2)∫ψ²|e_v−e_w|². Relaxing high w to arbitrary spatial functions, a_H≥c I yields pointwise minimizer and strict local lower
 **Hess U_eff[v,v]−v·a_L v ≥ Eν ∫ `[c α ψ(s)²/(c+α ψ(s)²)] |e_v(s)|² ds`, α=ũ/2.**
No operator sup ||ψ||∞, no spectral projection replacement as equality. This is genuine positive Schur lower, stronger than a_L. It also avoids needing discarded conditional covariance magnitude separately.

## 2. True conditional field variance lower via Fisher and actual kernel

Let K_H(s,r)=Σ_{i∈H} e_i(s)e_i(r) real orthonormal projection kernel, K_H(s,s)=N_H (complete Fourier conjugate pairs), ∫|K_H(s,r)|²dr=N_H. Let
 A(s)=N_H⁻¹∫|K_H(s,r)|² Eν ψ(r)² dr.
For linear y(s)=a_s·y, actual conditional two IBP identities
 Eν[(y(s)−mean)(a_s·∇_H U)]=V⁻¹||a_s||²,
 Eν(a_s·∇_H U)²=V⁻¹ Eν[a_s·U_HH a_s].
Cauchy and actual U_HH=a_H+α P_H M_{ψ²}P_H ≤ in quadratic form C N_H+α∫Eψ² |K_H|² imply
 **Varν y(s)≥ n/[C+α A(s)].**
Upper subGaussian variance proxy n/c from conditional strong convexity as before. This lower uses inverse Fisher, not assuming Gaussian equipartition.

Conditional radial IBP for y (all low background fixed):
 n=Eν[y·a_H y+(ũ/6)∫ y ψ³].
Since y=ψ−x, ψ⁴−x ψ³≥(1/4)ψ⁴−C′x⁴ by Young, paid Eν∫ψ⁴≤C_M (n+||x||₄⁴) with constants only ũ and bounded n. In particular ||Eν ψ²||_{L²(ds)}≤C_M. The nonnegative translation-invariant normalized kernel |K_H|²/N_H has total mass one, so ||A||₂≤C_M. For weight π_v(ds)=|e_v|²ds,
 ∫A dπ_v≤||e_v||₄² ||A||₂≤C_v C_M.
Hence π_v-weight at least half has A≤2C_v C_M. On this set true Var y(s)≥c_{v,M} n.

## 3. Saturated local moment is positive O(n) on fixed directional weights

For each such s, conditional mean m(s) of ψ unrestricted. Strong log-concavity gives E(ψ−m)^4≤C n² (uniform projection norm). Thus E ψ⁴≤C(m⁴+n²)≤C_{v,M}'(E ψ²)² on the good set because Eψ²=m²+Var≥m²+c_{v,M} n. Paley-Zygmund for ψ² yields probability uniformly bounded below of ψ²≥½ Eψ²≥c n. Consequently E[cα ψ²/(c+α ψ²)]≥c'_{v,M} n (n bounded). Integrate π_v good set and §1:
 **Hess U_eff[v,v] ≥ v·a_L v + c⁺_{v,M} n ||v||².**
Homogeneous scaling restored, for all deterministic low directions with bounded spatial L4/L2 ratio. This is actual interacting thermal curvature lower of shell density order, valid for arbitrary bounded-L4 low background, not just Gaussian reference or constant background. Applied to each fixed finite-dimensional camera span, constants can be chosen uniform across normalized v therein.

This does not imply the whole remaining high band is uniformly convex after eliminating shells: arbitrary v can concentrate spatially, and sharp low projection x may not satisfy a uniform L4 bound without proof. Nor convert static Hessian to active irreversibility or Jp. The result may help an independent physical mass matching argument or next-shell proof only after actual directional assumptions are checked. No new data; Gate D unchanged.

## 4. Independent audit: improved weighted lower and band trace

At fixed x,s, actual 1D y(s) marginal is log-concave by Prékopa. It has universal centered fourth moment bound C Var², not merely high variance proxy O(n²). One elementary proof: for centered variance σ², Chebyshev gives survival S(−2σ)≥3/4 and S(2σ)≤1/4. Log-concavity of survival by Prékopa gives exponential tail beyond 2σ with rate log(3)/(4σ); apply to negative too and integrate fourth. Thus Eψ⁴≤C(Eψ²)² everywhere. PZ now directly gives E saturated local curvature ≥c_* n/[C+α A(s)] with uniform bounded n. Weighted Jensen:
 **Hess U_eff[v,v]−v·a_L v ≥ c_* n ||v||² / [C+α ||A||₂ (||e_v||₄/||e_v||₂)²].**
This removes the need for the good-set split. For normalized v within any complete retained conjugate-pair band B with N_B modes, ||e_v||∞≤√N_B and ||e_v||₄²≤√N_B, so a *weak* whole-band curvature lower c_M n/(1+√N_B) holds without uniform L4 ratio. It may vanish for broad bands, and does not pay negative bare mass of order one. Each normalized individual sine/cosine has ||e_i||₄²=√(3/2) (zero mode 1), hence genuine directional mean trace lower
 **Tr_B(Hess U_eff−a_B)≥c_M n N_B.**
Does not imply λ_min order n. Conditional on an independently established uniform passive E||x||₄⁴ bound, Markov and positive remainder give unconditional averaged fixed-camera curvature or band trace of order n. Sharp low cutoff L4 and active dynamics remain genuine separate debts.
