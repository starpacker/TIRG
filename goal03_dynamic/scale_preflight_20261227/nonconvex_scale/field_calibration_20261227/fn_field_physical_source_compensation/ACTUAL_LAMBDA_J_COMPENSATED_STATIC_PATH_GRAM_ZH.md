# 原实际 AMA λ/J 源矩阵：mass/field 补偿后的静态污染与路径 Fisher 独立性

原 actual continuous Galerkin M1, R3 原 H=0,r=u=1,g=.02；非 Gaussian、非校准盒替代。物理 λ,J 源来自 fn_history_original_typical/AMA_ONE_LOOP_EIGENFIELD_AND_STATIC_TRIAD_AUDIT_ZH.md: J=λ+κ1, bare λ=J=−g. Physical gradient and active directions:
 Vλ=−P|∇φ|²−2P(φΔφ)=∇ ∫φ|∇φ|²,
 VJ=2P(φΔφ).
Physical field/mass probes use F_H=e0, F_r=−X (or spatial harmonic mass/field, still degree≤1). No new physical integration, no new detector, no confirm. This is an actual full-state source result, not RG exponents or camera-specific dominance.

## 1. Full-state static contamination cannot be removed by mass/field Schur, even with λ adjustment

For true steady ρ>0, actual stationary parameter score s_F solves (A+T)s_F=δ^-_ρ F, δ^-_ρ F=−div F−F·∇logρ. This follows actual stationary response domain (prior ACTUAL_FINITE_R_PHYSICAL_RESPONSE_DOMAIN_ZH.md and ACTUAL_FINITE_R_PHYSICAL_RESPONSE_ANALYTIC_ZH.md for physical polynomial sources; alternatively differentiate localized stationary weak identity). If a physical compensated source F had zero static response in every full-state bounded smooth test, then δ^-_ρ F=0 distributionally. No field gap assumption needed.

**Use only previously proved logtail, not pointwise derivative.** Exact audit in restored fn_history_tail_b_projection/ACTUAL_TAIL_B_PROJECTED_CURRENT_ZH.md §1 proves true uniform finite-R logρ(X)=−U4(X)−U2(X)+χ3(X)+χ2(X)+O_R(||X||), U4=(u/24)∫φ⁴, χ3,χ2 homogeneous degrees 3,2. The audit warns unknown remainder cannot be differentiated pointwise. Let ℓ_T(e)=T^-4 logρ(Te)→−U4(e) uniformly compact and ∇ℓ_T→−∇U4 distributionally. For F=F2+F1+F0 polynomial degrees ≤2, zero divergence means
 [F2(e)+T^-1 F1(e)+T^-2 F0(e)]·∇ℓ_T(e)+T^-5 div F(Te)=0.
Smooth coefficient convergence and distributional limit imply **F2·∇U4=0 polynomial**. Therefore degree≤1 mass/field compensation cannot affect this necessary leading constraint. No differentiation of O(T) remainder or assumption about actual Fisher score tail.

Take one original R3 retained camera high mode k=(1,2,0) (A) or (2,1,0) (B), K=45, 2k outside cutoff. (Also mathematical k=(2,0,0), K=36, works.) Let e=m + t E_k, E_k=√2 cos(k·r), normalized Haar. Then P E_k²=1, P E_k³=(3/2)E_k. On actual sharp cutoff:
 P e³=(m³+3mt²)+(3m²t+3t³/2) E_k.
 Since Δ E_k=−K E_k,
 VJ(e)=−2K[t²+mt E_k],
 Vλ(e)=K[t²+2mt E_k].
Thus exact quartic contraction
 **〈P e³,VJ(e)〉=−K(8m³t²+9mt⁴), 〈P e³,Vλ(e)〉=K(7m³t²+6mt⁴).**
At (m,t)=(1,1),(2,1), two coefficient rows (−17,13),(−82,68) have determinant −90 (absolute90). For arbitrary F2=VJ+a Vλ, at least one normalized unit ray e_i/(||e_i||) has absolute leading polynomial coefficient
 |F2·∇U4|≥(uK/6)·90/[68·2^(5/2)+13·5^(5/2)] > uK/78.
At original R3 with K45,u=1, lower >15/26. This is a lower on leading polynomial in distributional scaling, **not** pointwise estimate of actual δρ F at finite X. For generic any linear combination α Vλ+β VJ, determinant forces both coefficients zero if leading polynomial vanishes; finite-R sharp cutoff essential to this particular fixture (full unprojected continuum integration by parts gives ratio−8/7). For every finite R with a shell mode above R/2 the same algebra works, but no uniform physical probability or scale bound on these rays.

Consequently no source VJ+a Vλ+bF_r+cF_H can have identically zero true full-state static score. Physical Schur compensation preserving mean/energy outputs (ordinary calibration, if invertible) certainly cannot eliminate full-state static contamination, even allowing additional λ mixing. More generally four static source scores linearly independent: zero combination first forces λ,J coefficients zero; remaining gradient F=∇U, δ^-_ρ F=0 ⇒ E||∇U||²=0 by true weighted IBP (polynomial moments/tail suffice), hence F=0 and the independent uniform field/mass coefficients zero. Actual static response Gram E s_i s_j is positive definite when using prior finite-R L² score domain. Even if one only takes weak response, the linear map of four directions to full-state stationary weak derivative functionals is injective as above.

A genuine bounded full-state source test exists: nonzero δ^-_ρ F distribution implies a compact smooth ψ with ∫ρ F·∇ψ≠0; stationarity derivative yields 〈s_F,Lψ〉=−〈F·∇ψ〉≠0, and Lψ is bounded on its compact support. The leading polynomial construction identifies scaled ray neighborhoods where distributional divergence cannot vanish for large T; if desired use compact bump divided by positive actual ρ on that compact region to relate unweighted distribution convergence to source pairing. No high-probability or numerical lower on this bounded test is claimed.

## 2. Exact actual physical path Gram and distinction of dynamic and static calibration

For the four independently declared physical drift sources F_i, denote centered actual stationary scores s_i. Their true path score on finite stationary continuous time interval [0,T] is
 S_i(path)=s_i(X0)+(1/√2)∫_0^T F_i(X_t)·dW_t
(base diffusion √2). At fixed finite R, previous actual physical derivative domain and local Girsanov give this identity; bounded truncations converge in L² by genuine stationary polynomial moments and the same localized finite-energy argument as original actual current flux score. No need unbounded Novikov claim. Initial score is orthogonal to each martingale by conditional martingale mean zero, and stationarity+isometry yield
 **I_path(T)_{ij}=〈s_i,s_j〉+(T/2)〈F_i,F_j〉.**
This is full latent path Fisher, not information accessible to noisy camera. Any fixed linear column subtraction (physical mass/field calibration) transforms both Gram terms by that same linear map, so cannot hide a surviving static score by redefining dynamic work. Since static Gram full rank, Schur score residual of J after projecting onto λ, mass,field in this metric strictly >0 at finite R. No numeric minimum eigenvalue or uniform scaling paid.

For a practical physical ordinary calibration let C_cal,ij=∂_j E O_i for declared independent field/mass observables, and C_J analog. When C_cal invertible, coefficients β=C_cal^-1 C_J remove those two scalar responses: F_J^cal=VJ−Σβ_i F_cal,i, s_J^cal=s_J−Σβ_i s_cal,i. Original R3 true ordinary field/mass response invertibility is independently proved in fn_history_original_typical/ORIGINAL_R3_ORDINARY_RESPONSE_GRAM_ZH.md; nonconvex future R does not inherit it (see NONCONVEX_PHYSICAL_RESPONSE_MATCHING_CRITERION_ZH.md). This calibration is valid physical operation, but exact source polynomial proof shows its full-state static score cannot be zero, irrespective of β or optional λ coefficient. It may still remove particular camera-visible static coordinates; not equivalent to zero full-state signal.

Additional exact contamination marker: Itô→Stratonovich under actual reference drift b:
 S_F=s_F(X0)+½∫ F∘dX−½∫(F·b+div F)dt.
Evaluating same physical score function on reversed path Θ gives
 **S_F(path)−S_F(Θpath)=s_F(X0)−s_F(X_T)+∫F∘dX.**
For a gradient source F=∇U, this is (s_F−U)(X0)−(s_F−U)(X_T). At equilibrium s_F=U−EU, hence zero. At actual nonzero drive, inverse response correction may generate endpoint odd contribution even from gradient perturbation. For compensated J with all other sources gradients, closed-path Stratonovich circulation of VJ is unchanged by calibration, but endpoint static score changes and cannot be entirely removed. This algebra does not imply even/odd score orthogonality under the nonreversible reference law; only the initial/martingale path Gram orthogonality above is asserted. Neither is the actual optical p_R or J_R defined through full path Fisher.

## 3. Why this is not yet a bounded camera-low source lower

Even choosing high mode k from actual A/B, the fixture uses hidden uniform mode m e0 (and full-state ray/tail neighborhood). The compact witness Lψ observes all relevant state coordinates and generally hidden generator terms. Full-state score rank does not imply projected rank of E[s_i|camera]. For a bounded low-only test proving uncompensated visible J static overlap, one must show **E[s_J|camera] is not in span of E[s_λ|camera],E[s_r|camera],E[s_H|camera]** (if desired modulo selected gauge), or obtain a quantitative projected score residual. Differentiating stationary Ward with low-only ψ does not do this automatically because Lψ includes hidden low/high thermal and cubic/active forces. Existing original B bare static triad nonzero fixes the combination λ=J=−g, not the compensated pure J direction. No proof of source-specific typical or fixed noisy camera projected overlap, no bound on J² competition through this theorem. This is an actual and stronger-than-Gaussian *full-state* contamination obstruction and a clean calibration Gram, not a replacement for actual low observable source matching. No new physics or Gate D PASS.
