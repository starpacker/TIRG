# 原真实 active stationary Galerkin：每个 retained low current component 严格非零

范围：真实连续固定物理 drive M1，有限 spherical Fourier cutoff，g≠0,u>0，真实 smooth positive stationary density ρ。No new physical sampling/confirmation/Phase04. 本文首次给 actual v_p 而非 Gaussian reference 的个别坐标非零（及有限 R inverse positive）；不意味着可见 noisy camera current / finite-gap movie 或 uniform critical exponent。

## 1. Physical special algebra 的 exact polynomial contradiction

用实正交 Fourier coordinates，unit Haar spatial normalization。真实场 φ=x e+y, x∈R，e=√2 cos(p·r) 或 √2 sin(p·r) 的单个非零 mode，y⊥e。假设 2p 保留于球（所有原相机非零 modes 在 R≥5 都成立）；记 Kp=|physical engineering wavevector|²>0。真实 drift b=−∇U+β， U 包含质量、quartic 及真正共轭场 H，β=gP|∇_spφ|²。真实概率速度 v=b−∇logρ，div(ρv)=0。假设 v_x≡0，光滑性将 almost-everywhere 等价提升 pointwise。

β_x=〈e,β〉=A(y)x+C(y)，其中 A(y)=2g∫e∇e·∇y=g〈−Δ_sp(e²),y〉 是线性，C(y)=g〈e,|∇y|²〉 是二次，self x² term=0 by Fourier orthogonality。于是
 logρ(x,y)=−U(x,y)+½ A(y)x²+C(y)x+F(y),
 v_y(x,y)=B2 x²+B1(y)x+B0(y),
 B2=g P_y|∇e|²−½∇_y A constant,
 B1(y)=2gP_y(∇e·∇y)−∇_y C linear, B1(0)=0,
 B0(y)=gP_y|∇y|²−∇F(y).
Stationarity now demands div_y v_y+∇_y logρ·v_y=0 for every x,y because v_x≡0. At y=0,
 ∇_y logρ(x,0)=−(u/6)x³ P_y e³ +½ x²∇A + constant.
The mass/kinetic derivative x e has no orthogonal y component; U_y quartic x² term proportional y zero at y=0; C'(0)=0. div_y v_y polynomial degree≤2 (B2 constant). Hence x⁴ coefficient of full stationary expression exactly ½〈∇A,B2〉 (x³×B1(0)=0, unknown B0 only x³ or lower).
For cosine e, e²=1+e_{2p,c}/√2, |∇e|²=Kp(1−e_{2p,c}/√2), and ∇A=2√2 g Kp e_{2p,c}. Thus B2=gKp e0−3gKp e_{2p,c}/√2 and
 ½〈∇A,B2〉 = −3g²Kp² ≠0.
Sine has opposite sign of e2 coefficients in both A and B2, same result. Contradiction. Therefore actual stationary v_x not identically zero for each real nonzero low coordinate (2p retained), independent of Gaussian reference, unknown stationary χ, perturbative weak-drive expansion, actual temperature or H. Requires actual smooth positive finite-dimensional stationary ρ (previously proved via Lyapunov + elliptic diffusion). This is physical-special algebra, not generic curl proof. It also does not require u nonzero in this particular coefficient, though stability for actual u>0 already ensured.

Zero mode e=e0, x=X0, φ=x+y,y mean0. β0=C(y)=g∫|∇y|² independent x, β_y unchanged with x (gradient of constant zero). If v0≡0 then logρ=−U+C(y)x+F(y), v_y=β_y−x∇C−∇F. In ∇_y logρ the x² term is −u/2 x² y, x³ term P_y e0=0. Thus stationary div_y at each y has x³ coefficient u/2 y·∇C=u C(y)≠0 for some y. Contradiction for u>0,g≠0. So actual v0 nonzero too. Gaussian u=0 case similarly x² coefficient−||∇C||², but no need extension beyond stationary existence.

## 2. Exact defect/jet identity for actual v_x without false null assumption

Define G(x,y)=∫_0^x v_x(s,y) ds. Since ∂x logρ=b_x−v_x, exact
 logρ=Lpoly−G, Lpoly=−U+½ A(y)x²+C(y)x+F(y);
 v_y=Vpoly+∇_yG, Vpoly=B2 x²+B1(y)x+B0(y).
Let S(x,y)=div_y Vpoly+Vpoly·∇_y Lpoly.
At y=0, S polynomial degree≤5 and coefficient x⁴ exactly −3g²Kp², independent of v_x or unknown F. Actual stationarity gives
 S=−∂x v_x−v_x b_x+v_x²−Δ_yG−∇_yG·∇_yLpoly+Vpoly·∇_yG+|∇_yG|².
Thus ∂x⁴ S(0,0)=−72g²Kp². Alternatively even 4th central difference using points ±2h,±h,0 isolates coefficient exactly (all degree<4 cancel, odd degree5 cancels). This is local forced defect. Since G(0,y)=0 and ∂x^a G=∂x^{a−1}v_x for a≥1, right derivative depends only on v_x mixed jets up to total order5 (including ∂x³Δ_y v_x) and known b/unknown F′ finite local coefficients. It follows that at least one such actual jet nonzero at origin. This strengthens nonvanishing: cannot hide all actual low current in region away from origin. Finite dimension and smoothness only; not a uniform lower until magnitudes controlled.

## 3. A genuinely finite-R quantitative H^-1 lower (non-numerical, enormous deterioration)

Standard finite-dimensional positive elliptic stationary PDE estimates give a rigorous bound from known physical drift coefficients without reading pointwise unknown ρ derivatives. For fixed R,N, true stationary smooth positive ρ solves Δρ−∇·(bρ)=0; b smooth polynomial. On B_2 (in actual real coordinate space), coefficients and their derivatives bounded explicitly by finite deterministic r,u,g,H,N,R. Interior positive-solution Harnack plus elliptic interior regularity (take C^7 density estimates normalized by sup; then divide by positive min) yield computable finite constant M_R≥1 bounding |∂^α v_x| for |α|≤6 on B_1 and bounding |∇_y F(0)|. Such constants may be expressed in terms of standard elliptic estimates; no numerical value claimed. This is valid for fixed N with positive solution and bounded zero-order divergence coefficient; does not presume uniform Harnack in growing dimension.

Define D=max of all relevant order≤5 jets |∂^α v_x(0,0)|. From derivative of right-hand side of §2, absolute bound C_R D+16(N+1) D² where C_R can be chosen from known b_x derivatives at0, bounded coefficients of ∇Lpoly,Vpoly at0 (uses ∇F(0) bound by M_R), and N. Indeed −∂x v_x coefficient≤D, −Δ_yG term≤(N−1)D, −v_x b_x uses degree≤3 b_x derivatives, mixed ∇G terms linear D, v_x² and |∇G|² have binomial sum≤16(N+1)D². Hence
 D≥δ_R=min(1,72g²Kp²/[C_R+16(N+1)])>0.
No unknown derivative value enters δ_R (only known bounds M_R etc). Choose h≤min(1/20,δ_R/(10M_R)); iterated coordinate forward differences of order m=|α|≤5 obey exact integral formula
 Δ_h^α v_x(0)/h^m=average of ∂^α v_x over m-step box.
Difference from derivative at0≤m h M_R≤δ_R/2. Binomial absolute coefficient sum ≤2^m≤32; thus there exists some point |X_*|≤5h≤1/4 with
 |v_x(X_*)|≥A_R=δ_R h^5/64>0.
For m=0 same lower trivial. Since ||∇v_x||∞≤√N M_R, choose r_b=min(1/4, A_R/(2√N M_R)), on B(X_*,r_b) current same sign and magnitude≥A_R/2.

Get actual absolute density lower: previous true radial moment Eρ||X||²≤Z_R known. Put L=max(2,sqrt(2Z_R)+1); Markov assures ρ(B_L)≥1/2. Positive-solution Harnack ratio on B_L using known drift coefficients on B_{2L} gives sup_{B_L}ρ≤H_R inf_{B_L}ρ with finite deterministic H_R. Hence inf_{B_1}ρ≥1/(2 H_R Vol_N(B_L)). Select smooth bump ψ supported B(X_*,r_b), =1 on inner radius r_b/2, |∇ψ|≤C_b/r_b (dimension-independent radial profile constant possible). H^-1(ρ) variational definition (center ψ if required; Eρ v_x=0 by stationary integrated current, finite moments) gives
 ||Aρ^-1/2 v_x||₂ ≥ |Eρ v_x ψ|/||∇ψ||₂
 ≥ [A_R/2][1/(2 H_R Vol_N(B_L))] Vol_N(B_{r_b/2}) r_b/C_b >0.
This is a strict finite-R positive bound in principle using known generator and generic elliptic constants, no unknown pointwise density/derivative measurements. If actual global Aρ inverse fails gap, variational negative norm may even be infinite; positive remains. A similar quantitative variant zero-mode chooses fixed y0=t e_q, 0<t≤1/4, q≠0, then ∂x³ S(0,y0)=6u C(y0)≠0 and jets≤4; same local argument.

The bound is **not uniform or useful magnitude**: N grows O(R³), L~sqrt R by radial, drift derivatives on B_{2L} grow, high-dimensional Harnack and local Schauder constants may explode, and volume ratio (r_b/(2L))^N may collapse extremely fast. Thus even perfect pointwise contradiction does not provide RG physical low-current H^-1 exponent lower (g² itself decays R^-1). It clarifies why the y=0 local argument cannot certify scale. A possible true scale route must replace local compact ball by weighted typical-state cylinder or use signed global stationary moment on actual law. No such bound proved here.

## 4. Generic no-go of reference transfer; physical structure is essential

Actual simple nonGaussian example on R³ coordinates x,y,z:
 U=(x²+y²+z²)/2+λ y⁴/4, λ>0,
 V=(0,jxz,−jx(y+λ y³)), j≠0,
 b=−∇U+V, stationary ρ∝e^-U.
Indeed div V=0 and V·∇U=0, actual v=V with v_x=0 exactly. True x-independent OU and confining potential; radial/weighted U Lyapunov ensures nonexplosive invariant existence. But physical curl cross db_xy=j z, db_xz=−j(y+λ y³). In standard Gaussian Q_G2 reference, corresponding inverse tensor entries S_G,xy=j z/3, S_G,xz=−j[(1+3λ)y/3+λ:y³:/5] (exterior signs common). Transfer to actual ρ using reference tensor divergence gives low row (positive-div convention)
 (div_ρ S_G)_x=(2jλ/15) z(3y−y³) ≠0.
Symbolic fixture checks exact. Thus even a nonzero transferred reference low current H^-1 norm and actual curl involving low mode need not imply actual v_x nonzero in general nonGaussian generator. Physical polynomial contradiction §1 specifically rules this out in M1, not in arbitrary active model. The example does not share original physical β shape or prove any failure for M1.

## 5. Full actual low current != observed low conditional current

Even if actual v_x(X) is nonzero, stationarity alone gives E[v_x|X_x]=0 for one coordinate under integrability; real line has zero stationary marginal divergence-free flux. More generally conditional camera current E[DO v|O] may vanish in multi-mode readout. Full actual v_x nonzero does not imply original noisy camera finite-lag odd path density. On physical ε line, internal R fixing A maps ε→−ε, so its conditional current/readout law even in ε; first weak derivative absent, consistent previous A full response. Pure Hodge j axis with exact unbroken symmetry is an explicit all-history A invisibility case even when full current exists. Current proof does not remove original true Jp projection/finite-gap sign, finite physical drive higher terms and dynamic time-scale burden. No Gate D claim.
