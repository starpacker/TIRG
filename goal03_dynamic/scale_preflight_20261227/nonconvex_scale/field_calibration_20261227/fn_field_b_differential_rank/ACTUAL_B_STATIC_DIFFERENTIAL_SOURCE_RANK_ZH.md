# 原 B noisy static score 的真实局部 λ/J rank：adjoint barrier 与条件 tail Laplace

同一 original actual finite Fourier Galerkin M1, R3/R4, fixed u>0, K and detector. Vλ=−P|∇φ|²−2P(φΔφ), VJ=2P(φΔφ), bare λ=J=−g. 物理 mass/field adjustment degree≤1. 本页把 root finite identifiability 真正提升到 differential stationary score rank；不是 finite-gap arrow、不是 typical magnitude 或 RG scaling。无新增物理积分/确认。

## 1. Actual finite-R domain 扩至任意 declared quadratic physical source

Reference invariant ρ>0, L=−A+T, A=−ρ^-1 div(ρ∇), T=v·∇, divρ v=0. Exact sources:
- tirg_static_drift_draft/nonconvex_scale/field_calibration_20261227/ACTUAL_FINITE_R_PHYSICAL_RESPONSE_DOMAIN_ZH.md §2: previously established global Lipschitz remainder theorem; logρ=−U+χ3+χ2+W, ∇W bounded, symmetric ground-state Poincaré true finite R.
- same directory ACTUAL_FINITE_R_PHYSICAL_RESPONSE_ANALYTIC_ZH.md, first paragraphs: actual quartic logtail and globally Lipschitz residual, ∫ρ Z²f²≤C_R(∫ρ|∇f|²+∫ρ f²), Z=||X||², and bounded energy multiplication/resolvent for any polynomial F degree≤2. Cutoff T boundary controlled by ∫(1+Z) f²ρ. It explicitly conditions extension to quadratic physical perturbations on compact-parameter uniform tail transport.
- fn_history_tail_b_projection/ACTUAL_TAIL_B_PROJECTED_CURRENT_ZH.md §1–2: exact quartic transport/Kato stationary tail audited; actual conditional Laplace with every hidden centered finite moment uniformly on compact visible nonzero directions.
- fn_history_original_typical/ama_tail_matrix/ACTUAL_B_TAIL_LAMBDA_J_IDENTIFIABILITY_ZH.md and ACTUAL_B_TAIL_LAMBDA_J_MATRIX.json: exact visible λ/J two-ray matrix and finite tail proof.

The remaining domain extension for arbitrary Vλ,VJ combination is legitimate: fix U4, noise, Galerkin cutoff. For B2=λ Vλ+J VJ, homogeneous χ3 solves G·∇χ3=B2·G, G=∇U4, chosen via quartic gradient flow decaying to origin. Solution linear in B2. χ2 solves G·∇χ2=−(B2−∇χ3)·∇χ3, quadratic in coefficients. The previously audited smooth transport C³/C² estimates involve fixed U4 and finitely many homogeneous polynomial coefficient sources; basis linear/quadratic decomposition gives uniform annular norms for χ3,χ2 over any compact small parameter set, including λ,J,r,H. Consequently Kato barrier residual constants and quartic radial confinement are uniform over such compact set. Nonexplosive stationary actual elliptic laws unique; tightness+elliptic local regularity gives parameter-continuity of densities on compacts and uniform positive local bounds, as DOMAIN §1. Ratio h_t=ρ_t/ρ≤C exp(C_R(1+||X||³)) because same quartic leading term even when quadratic physical vertex changes. True quartic tail pays h_t² times polynomial weights. Thus the DOMAIN proof ∥∇(s_t−s_u)∥≤∥(h_t−h_u)F∥₂ applies with arbitrary F degree≤2, h_t→1 locally+dominated, true centered H¹ derivative exists. ANALYTIC bounded multiplication applies identically, giving local actual directional score
 **s_F=(A+T)^−1(−div F−F·∇logρ), s_F∈H¹(ρ), Eρs_F=0.**
No uniform critical λ_R or analytic radius asserted. Elliptic interior bootstrapping gives smooth s_F. 

## 2. Exact leading homogeneous score, via exterior comparison not parameter-differentiating O(t)

Use actual Lipschitz tail citation DOMAIN §2 and ANALYTIC: ∇logρ=−G+O_R(1+||X||²) (χ3 gradient degree2, χ2 degree1, U2 derivative≤linear, ∇W bounded). This is a previously proved derivative result, not obtained by differentiating a merely bounded Kato remainder. True adjoint generator L†=Δ+b†·∇, b†=2∇logρ−b=−G+O_R(1+||X||²), and A+T=−L†. Therefore signed score equation in actual state space:
 (−L†)s_F=−div F−F·∇logρ=F2·G+O_R(1+||X||⁴).
Let χ_F homogeneous degree3 solve G·∇χ_F=F2·G, exactly same quartic transport as leading tail coefficient, but now for physical directional derivative F2. For lower degree mass/field F2=0 use χ_F=0. χ_F exists and is smooth enough away from origin by fixed-U4 transport, extend smoothly inside any compact (does not alter leading homogeneous polynomial away origin). Since ∇χ_F=O(r²), Δχ_F=O(r), actual adjoint gives
 (−L†)χ_F=F2·G+O_R(1+||X||⁴).
So q=s_F−χ_F ∈H¹(ρ), smooth, solves |(A+T)q|≤C_R(1+r⁴).

Barrier w_C=C(1+r²), r=||X||. Exact
 (A+T)w_C=−2CN−2C b†·X≥2C (4 U4(X))−C_R C(1+r³).
U4=(u/24)∫φ⁴≥(u/24)r⁴, hence outside sufficiently large ball w_C has (A+T)w_C≥c_R C r⁴. Choose C large to dominate both signs of source; add constant M so ±q−w_C−M≤0 on entire chosen compact (smooth local q). Then for exterior positive part z_+=(±q−w_C−M)_+, use variational test with radial cutoff χ_N² z_+. It vanishes on compact. Diffusion terms yield ∫χ_N²|∇z_+|² up to boundary O(∫shell z_+²/N²)+small gradient absorption. Skew term (in region z_+>0)
 ∫χ_N² z_+ T(±q−w_C−M)=−∫z_+² χ_N v·∇χ_N,
 using divρ v=0. Actual v polynomial ≤C_R(1+r)^3 ⇒ absolute boundary ≤C_R ∫_{N≤r≤2N}(1+r²) z_+²ρ →0. This follows actual H¹ ground-state weighted bound ∫r⁴ z_+²ρ<∞ (z_+∈H¹ because q,barrier polynomial integrable). No unjustified L∞ inverse estimate or exterior gap. Source sign gives limit ∫|∇z_+|²≤0; z_+=0 since vanishes on compact and ρ>0 connected. Apply both signs, yielding
 **s_F(X)=χ_F(X)+O_R(1+||X||²)** pointwise outside compact, globally after changing constant.
This is the required degree-three stationary score estimate derived from actual adjoint, not from differentiating an unspecified O(r²) Kato tail in physical parameter.

## 3. True B marginal score leading term and differential rank

Visible B coordinate o=x_o=t e along compact nonzero visible directions e. Actual conditional Laplace (tail audit §2) gives hidden state X=t x_*(e)+z, with x_*(e) unique quartic minimizing extension and conditional z bounded in all fixed Lp (indeed converges to hidden shift z0), uniformly on these e. By degree-three homogeneity, polynomial growth and continuous χ_F away origin,
 E[χ_F(X)|B_latent=t e]/t³→χ_F(x_*(e))
 uniformly compact; error from actual O(1+||X||²) score after division t³ is O(1/t) using conditional second moment. Thus actual projected static score
 **s_{F,B}(t e)/t³ = E[s_F(X)|B_latent=t e]/t³ → χ_F(x_*(e)).**
Uniform convergence of functions is sufficient: if projected score identically zero, limiting homogeneous function vanishes for all e, so its Hessians along two pure rays vanish identically. No differentiation of the remainder or interchange of t-limit with visible derivatives. Conditional expectation smooth/continuous on visible compact sets follows actual ρ smooth plus quartic tail and s_F polynomial bound, so a.e. zero implies all e. More generally ratio linearity lets us take any mixed source F=aVλ+bVJ+cF_r+dF_H; lower-degree compensators have χ_F component zero.

The exact root symbolic matrix (independent actual quartic hidden graph, not frozen hidden=0) of cross-Hessians D²(χ_F∘x_*) is, at R3:
   [−9√2,       63√2/10]
   [81√2/2,    −1899√2/28]
 determinant 24867/35 ≠0.
R4:
   [−45√2,     5301√2/70]
   [−30√2,      22998√2/391]
 determinant −2052594/2737 ≠0.
I reviewed transport equations and symbolic construction: source bilinear convention Vλ=−gradient−(fΔg+gΔf), VJ=(fΔg+gΔf); DB=2 bilinear. Both pure rays have 3k outside; G=αe, H block shifts ±2k, unique tangent graph J and hidden second derivative correction −(H_hh^-1 d_h)·D²G(J_v,J_w). This exactly matches score χ_F transport above; the R3 determinant arithmetic independently agrees. Root original code/JSON remain unchanged.

Consequently **at actual original R3 and analogous actual R4 B geometry, projected static score columns λ,J are independent modulo every mass/field compensation**. This is a genuine differential rank, not merely finite parameter law identifiability or tail difference without derivative. No assertion the projected mass/field columns themselves are independent. No R5+ extrapolation of the two-ray geometry: 3b can enter cutoff.

Original noisy B single-frame observed derivative signed measure is convolution of latent marginal response with actual Gaussian noise. Since ρ s_F∈L¹ (H¹/L²), projection is finite signed measure; Fourier transform Gaussian factor nonzero everywhere. Convolution injective: no nonzero λ/J combination can become zero signed observed measure under any mass/field compensation. In finite-dimensional response-image span, real/imag characteristic test evaluations separate every nonzero signed measure. Choose finitely many such bounded smooth camera-only tests whose evaluations span the dual response image, then linearly combine to annihilate nuisance response columns and give two independent λ/J rows. This gives **existence of actual bounded smooth B-camera-only local differential tests** even after static calibration. No test amplitudes, explicit optimal frequencies, positive probability typical core, or relative uniform norm paid; tail argument may use arbitrarily rare visible amplitudes.

## 4. Scientific scope

The actual score response proof provides a stronger physical obstruction: the pure J static contamination is not removable even at full original noisy B single-frame differential law by λ and/or mass/field calibration. It does not alone prove its contribution to A conditional five-frame direction, nor a lower on typical-field weights, nor J² domination or true critical p_R power. Different source directions can scale differently, and camera-reachable temporal response may still suppress the contamination. The independent fixed h=.004 A b,c power signed propagation and uniform critical subpower estimates remain unpaid. No new physical integration, no confirmation, Gate D NOT PASS.
