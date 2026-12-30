# 夜间并行轮 23：高壳实际非平衡生成场覆盖 98.24% 模态；clamped background 的快时钟与复合谱严格定标

**Gate D OPEN。** 从原 broad UV .5 cutoff (87.5%) 大幅推进：真实 interacting active-vs-passive clamped law，在固定原 a=.18sqrt3, τ≥−.234、常数低背景 q=0 时，**β=.26 simultaneous high band (98.24% sphere volume) 的生成场严格 >.0036**；β=.27 的 |q|≤.5 整窗严格 >.0074，β=.35 (95.71% band) 覆盖 |q|≤1.7。给出真实 clamped 非平衡背景的 source susceptibility、EPR 与物理混合率。仍不能把 clamped reference 当原 endogenous conditional law；零新物理积分/确认。

## Gate 1 — 被忽略的负 Sobolev active forcing 与真实被动 Brascamp–Lieb 二次谱

Use original fixed physical spectral ball, H=retained modes β≤|p/R|≤1 (no q mode), constant q background. True passive interacting high Gibbs Y with 9K+τ=A_H>0 for all β≥.26, quartic potential ∫(q+Y)^4/72 convex; actual active y is same high drift plus a P_H |DY|², coupled with same original high Brownian noise. Translation symmetry gives EY_p=0. Hargé centered convex domination (primary: https://doi.org/10.1007/s00440-004-0365-8, already used in 3f147f3) gives Gaussian-OU upper moments for this actual passive Gibbs; not substituting a Gaussian law. In particular σ0²=4π∫_β^1 r²/(9r²−t)dr upper, G_U=(n_H+tσ0²)/9, d_G=(5G_U²/3)^1/4 upper. Actual passive high gradient lower from Fourier-coordinate Fisher IBP and Jensen:
```
G_Y ≥ n_H/[9+((q²+σ0²)/6)*3(1−β)/(1−β³)].
```
Old .5-band proof used full forcing norm a||P_H|DY|²||₂ and X≤K/β; the 1/β loss is large. Instead retain derivative duality:
```
a〈w,P_H |DY|²〉 ≤ a||D w||₂ ||K_H^-1/2 P_H |DY|²||₂.
```
We can bound precise **actual** centered Fourier power of |DY|² in passive Gibbs by Brascamp–Lieb (conditional q fixed, reference Hessian ≥V A_H). For q-independent nonzero output k, mean vanishes by translations. Complex coefficient β_k=⟨e_-k,|DY|²⟩ derivative in unitarily complexified real basis:
∂_p β_k=−2(p·(k−p))Y_(k−p).
BL for real+imag gives
```
E |β_k|² ≤ (4/V) Σ_{p,k−p∈H}
        (p·(k−p))² E|Y_(k−p)|² / λ_p
 ≤ (4/V²) Σ (p·(k−p))²/(λ_p λ_(k−p)),
λ_p=9|p/R|²−t (worst mass).
```
No fourth-moment Gaussian Wick equality assumed; projected quadratic not generally convex, so applying convex domination to its square directly would be wrong. BL derivative plus true coordinate variance upper pays this gap. Sum with inverse |k|²:
```
F_K²/a² = E||K_H^-1/2 P_H |DY|²||²
 ≤ lim_R 4/V² Σ_{p,q,p+q∈H}
        (p·q)²/[|p+q|²(9p²−t)(9q²−t)].
```
All wavevectors above physical rescaled. Continuum Riemann integral is ordinary finite (β>.1613). Polar variables r=|p|,s=|q|,w=|p+q|, angular measure 8π² r s w dr ds dw. Thus exact upper integral
```
8π² ∫_β^1∫_β^1 r s /[(9r²−t)(9s²−t)]
 ∫_{max(β,|r−s|)}^{min(1,r+s)} (w²−r²−s²)² dw/w dr ds.
```
Integer outward quadrature implemented: N=500 cells, use radial prefactor decreasing at cell left; w interval outward union, convex quadratic in P=r²+s² achieves upper at either endpoint. Analytic inner primitive w⁴/4−P w²+P² log w. Compute log endpoint upper/lower with exact atanh rational series 22 terms and geometric remainder; all fixed scale integer ceiling/floor. Strict continuum margins padded 1e−5 for eventual finite-R lattice bounds (spherical boundary measure zero). 

## Actual active clamped source comparison

w=y−Y, z=q+(y+Y)/2, X²=E||w||², K²=E||Dw||², Q⁴=E||w||₄⁴, Z²=E∫z²w². Same-noise stationary secant identity retaining high derivatives (previous 043c5c0a/3f147f3) now improves to
```
(9−t/β²)K²+Q⁴/72+Z²/6 ≤ [F_K+2a d_G Q+(a/2)Q²]K .
```
The passive cubic forcing is absent because Y is true interacting passive law, not OU approximation. Active base forcing uses exact negative Sobolev upper F_K; mixed term Hölder with passive gradient fourth moment and self term integration by parts. Positive source difference:
```
G_y≥(sqrt(G_Y_lower)−K)_+²,
|E∫[(q+y)^3−(q+Y)^3]|≤3 Z(sqrt(q²+σ0²)+K/(2β)) +Q² K/(4β).
```
Use feasible D_*=B(Q)K−(9−t/β²)K²−Q⁴/72≥0 and Z≤sqrt(6D_*); exact 2D integer secant certificate over Q,K grid .001 with provable caps from Q²≤sqrt(18/kin)B(Q) and K≤B(Qcap)/kin. All tests use original a²=.0972, mass window t=.234, no new physical samples. Bounds on BL integral and σ0² recorded separately; exact code preserves pos/neg.

| β | high volume fraction | |q| max | actual active-minus-passive force lower (nat-independent drift units) |
|---:|---:|---:|---:|
|.26|98.2424%|0| >.00363 |
|.26|98.2424%|.3| >.00099 |
|.27|98.0317%|.5| >.00740 |
|.28|97.8048%|.8| >.00648 |
|.30|97.3%|1.1| >.00810 |
|.32|96.7232%|1.3| >.00978 |
|.35|95.7125%|1.7| >.00324 |
|.37|94.9347%|1.8| >.00547 |
|.40|93.6%|2.0| >.00504 |
|.45|90.8875%|2.4| not certified |
|.50|87.5%|2.75| not certified |

The force difference is a E G_y minus the cubic skew difference /18; all q-linear/constant terms exactly cancel. At q=0 passive cubic mean=0 by inversion, so a E G_y−E∫y³/18 strictly positive. At general ±q symmetric interval, passive force odd and active-minus-passive uniformly positive ⇒ actual clamped **even** force strictly positive for all q in range. This confirms fixed positive active drive generates a field-like bias across almost all modes, without weak-a extrapolation.

Primary literature audit: Caballero & Cates, PRL 124 240604, https://arxiv.org/pdf/2002.02281 v3, supplement eqs. (1),(5)–(7), gives λ and κ1 flow **near an already tuned critical point**, not proof that our fixed bare zero-field line is that critical trajectory. Their drift active part -λ|∇φ|²+2κ1φΔφ produces shell-mean uniform forcing −(λ+2κ1)E|Dφ_H|² at constant low background; original a=−λ, κ1=0 gives positive sign. A relevant uniform source is allowed because fixed a destroys φ↦−φ symmetry. The actual finite-drive clamped sign above verifies this mechanism more strongly than Gaussian tadpole alone, but the remaining lower complement and endogenous correlations could alter the effective field, and a true shifted critical mean might exist. **Cannot certify original zero-field no-go**, constant-high reference must not be identified with conditional stationary law. This is precisely the field-tuning issue the roadmap §4 explicitly notes.

## Gate 1 / 3 — explicit actual clamped high background has bounded composite susceptibility and an independent fast clock

For β=.35, |q|≤1.7, actual clamped active high state y has:
E||y||²≤(sqrt(.984)+.16/.35)²<2.104, E||y||₄⁴≤[(3*.984²)^(1/4)+1.344]^4<50, E G_y>(sqrt(.3886658)−.16)²>.214. All from certified coupling, actual passive dominance and Q,K caps. Common metric (826822c) high forward contraction κ=.579576645, metric factor .76. Hence actual clamped stationary Poincare
```
Var(F) ≤ (1/(.76 κ V)) E||∇_H F||²,
true stationary L² mixing δ_H(s)≤exp(−.76κ s), .76κ>.44.
```
One proves variance dissipation + actual tangent gradient propagation and then uses Poincare again for the L² semigroup, not a Gaussian clamped law. For Fourier coefficient of high-square y², gradient in complexified unit e_k has norm ≤2||y||, so **V Var((y²)_k)<20** uniformly all k (also centered k0). Pure high composite F=aG−q A/6−C/18 has gradient 2aKH−q y/3−P_H y²/6, actual squared mean bounded from above, so **V Var(F)<16** conservatively. Thus isolated clamped high indeed has the two types of short-range composite covariance bound required in ROUND16 (within this fixed β reference); actual original high after conditioning on all low histories still NOT proved to possess them.

Its full true EPR positive extensive, not only field bias. In this actual clamped steady law, active curl =−2a T_y, Tψ=P_H[K,M_ψ]P_H (constant q commutes). To give explicit lower, for source k with radius∈[.35,1], choose p+k/2 in ball radius .07 around .2 k_hat+.55 v_perp; both p,p+k lie in H (minimum norm>.47, maximum<.97). Fourier difference |p+k|²−|p|²≥.26|k|, and ball count yields λ_H(k)>.00008 V |k|² for sufficiently large R (use radius .069 volume times .26² >.000093). Also λ_H≤N_H. Thus L=E||T_y||HS²>.00008 V*.214=.00001712 V. True score trace from marginal divergence identity for the clamped invariant law: E||s_H||²/V²=9n2_H+n_H(τ+(q²+E||y||²)/6)<27. Clip φ(y)=clip(y,±10000), ||φ−y||²≤Q/10000². Then E〈T_φ,T_y〉 ≥L−sqrt(L*4.189 V*50/10000²)>.000010 V. As ROUND15, IBP exact includes div T_φ=(N_H K−Tr K_H)P_H φ'; ||div||≤N_H, ||T_φ||op≤10000. Thus denominator root≤52000V, and true clamped entropy-production rate
```
Σ_H≥ V a²(.000010 V)^2/(52000 V)^2 > 3×10^-21 V.
```
Upper O(V) from actual gradient force projection and Q (|Dy|⁴≤C||y||₄⁴ by band multiplier). Therefore clamped active high reference is genuinely irreversible with extensive EPR while physical mixing remains uniformly fast. The original critical singular EPR must not be obtained by simply subtracting this reference: required actual high posterior/history transfer still missing. 

## Gate 2 / 3 — actual clamped short-range background cannot carry power-law arrow at original slow lag

The ROUND20 ordinary-moment KL/mixing estimate applies to **this clamped reference** for any fixed number of retained high-mode noisy readouts at frozen physical lag h_R=.004 R² (analytical comparison; no new camera run, original A/B low modes not replaced). True δ_H(h_R)≤e^(-.44 h_R) and true fixed p moments bounded by convex comparator+contractive clamped Gaussian response, so I_high(h_R)≤C R exp(-c R²). Thus we have a concrete interacting active reference with truly extensive EPR, yet exponentially invisible at the original slow cadence without requiring criticality. It is **not a critical C1 example** and not the singular signal; it is the background mechanism that Gate D must distinguish from actual long-wave information. Only genuine low-sector slow memory/endogenous feedback can change this fast clamped route in the original model. Original R3 conditional IA<IB remains; actual critical-scale signed finite-gap contrast/Jp vs J²/clock all OPEN.

Next target actual transfer of these nearly-full high-band *even force* and bounded clamped composite susceptibilities to true endogenous lower-mode history; ROUND17 conditional MI bound and ROUND20 random Schur work give explicit missing quantities. **No actual critical/no-go or Gate D PASS.**
