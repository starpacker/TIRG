# True passive score derivative tail and original-camera weak g² large-ray coefficient

Original finite Fourier cutoff M1, fixed u>0,r,K, source β=P|∇φ|². No new physics. This derives actual passive perturbative coefficient directly, avoiding differentiation in amplitude of unknown finite-drive Kato tail remainder. Finite cutoff only. Prior root tirg_actual_projected_score_obstruction/REPORT_ZH.md establishes uniform quartic coming down/mixing and scalar homogeneous score tail. Current report adds spatial C²/C¹ derivatives and conditional camera projection.

## 1. Actual interacting Poisson score C² homogeneous tail

Let L0=Δ−∇U·∇, μ∝e^-U, s=−∫_0∞ P_v F dv with F=div_μ β, centered; F polynomial degree≤5. U4 strictly convex quartic (Hess≥0), U2 quadratic Hess bounded below at fixed R. Define deterministic quartic gradient flow φ_τ(e) and S(e)=−∫_0∞ F_5(φ_τ(e))dτ, homogeneous degree3. Here F_5=−β·∇U4.

At initial X=A e (use amplitude A, not camera), scaled Z_τ=X_{τ/A²}/A, noise √2/A², drift −∇U4(Z)−A^-2 ∇U2(Z) (uniform field lower term if used). On τ≤A², first spatial tangent J=∂_e Z has op norm ≤exp(Cτ/A²)≤C, by convexity of quartic Hess. Second tangent J2 satisfies variation of constants forced by D³U4(Z)[J,J], so ||J2||≤C∫_0^τ ||Z_v|| dv. Constants finite-R. True coming-down yields ||Z_τ||_{L^p}≤C_p(A^-1+min(||e||,τ^-1/2)) for τ≤A²; for e in compact sets. Therefore ∥J2∥_{L²}≤C(1+√τ) for τ≥1. Differentiating scaled integrand A^-5 F(A Z_τ) twice gives terms A^-3 D²F(AZ)[J,J], A^-4 DF(AZ) J2. For τ≥1, each L¹ bounded by C τ^-3/2 (plus lower-degree terms, which are bounded by same because A^-1≤τ^-1/2). First derivative integrand C τ^-2; scalar τ^-5/2. The J2 product follows stochastic Cauchy with derivative F L² degree4 and J2 L². These are integrable on [1,∞), uniformly A. On compact τ intervals, scaled SDE and both tangent ODEs converge to deterministic flow derivatives uniformly on compact initial e, localizing with true moment bounds. Thus early-time integral converges in C².

Late physical time v≥1 derivatives are uniformly integrable in initial state: first use true coming-down to bound P_{1/4}F uniformly and Doeblin to give centered exp decay at later times. Smoothing at fixed time via Bismut gradient (√2 noise, J≤e^{Cv}) gives ∥∇P_{1/4}f∥∞≤C∥f∥∞ for bounded f. For second derivative split P_{1/2}=P_{1/4}P_{1/4}; differentiate first Bismut formula, with outer f now Lipschitz. The derivative of stochastic integral uses D²X, whose L² norm is uniformly bounded by C∫_0^{1/4}∥X_v∥₂dv≤C (coming down v^-1/2 integrable), and first J globally bounded. Cauchy yields ∥D²P_{1/2}f∥∞≤C∥f∥∞. Localize initial derivative and passing limit by these bounds, no globally smooth unbounded test needed. This pays late-time ∫ derivatives uniformly (times [1,2] using bounded coming-down, thereafter exp mixing). After dividing by A² for first spatial derivative and A for second, these late terms vanish.

Consequently true passive s obeys
  |D^k s(X)|≤C(1+||X||^{3-k}), k=0,1,2,
  **A^{-(3-k)} D^k s(Ae) → D^k S(e)** uniformly on compact e away origin (and scalar globally by previous proof). Derivative bounds use scaling e on unit sphere and bounded small-state smoothness. No differentiating unknown fixed-drive tail.

Let j=β−∇s. True second log-score q solves L0 q=j·∇s, with constant immaterial. Source growth O(1+|X|⁴), derivative O(1+|X|³) by above. Scaled source converges C¹ to (β−∇S)·∇S (degree4). Using same first tangent/coming-down, derivative integrand τ^-3/2, scalar τ^-2; late smoothing as before. Thus
  Q(e)=−∫_0∞ [(β−∇S)·∇S](φ_τ(e))dτ homogeneous degree2,
  **q(Ae)/A²→Q(e), ∇q(Ae)/A→∇Q(e)** locally uniformly away0, with growth O(1+|X|²), gradient O(1+|X|). Additive normalizing constant harmless.

## 2. Original measured A camera conditional projection at passive base

Let V be any original physical measured linear subspace contained in parity E (includes genuine A/common b,c); H=V⊥. For nonzero e∈V, x*=e+y*(e) unique minimizer of U4 on V affine plane. Quartic Hess strictly positive at x* (finite-dimensional trigonometric product argument), H_hh positive. x* R-even by parity uniqueness. Passive conditional hidden field at measured amplitude A e has y=A y*+z/A. Direct quartic Taylor and positive Hess give all moments of z bounded and convergence to Gaussian with covariance H_hh^-1, mean −H_hh^-1 (∇U2(x*))_H (constant-in-A linear term from U2 expansion!). This auxiliary Gaussian is a rigorous Laplace limit of true passive conditional density, not replacing physical stationary measure at finite amplitude. Mean may be nonzero in unobserved E components, but odd block mean zero and H_hh block diagonal under parity. Actual H=0 external field here; linear field term scales A^-1 in z and vanishes. Uniform conditional domination near compact e away0 follows from quartic strong convexity and absorbing bounded linear U2 term.

s and j_V both R-odd and vanish on R-even states, including A x*. Therefore actual C² score tail and β quadratic give at y=A y*+z/A:
  s/A → S_h(x*)·z, only odd z enter;
  j_V → D_h(β−∇S)_V(x*) z, only odd z enter.
Moment dominated convergence: line segment from A x* to A x*+z/A; growth of ∇s O(1+|X|²), D j O(1+|X|), multiplied by z/A gives respective O(A |z| [1+|z|²/A⁴]) and O(|z|[1+|z|/A²]), dominated after normalization by fixed polynomials in z. Q gradient tail similarly. From exact weak original current coefficient vbar_V^[2]=E_μ[(s j−∇q)_V|x_V], obtain
  **A^-1 vbar_V^[2](Ae) → F2(e)=D_h(β−∇S)_V H_hh^-1 S_h−Q_V(x*)**.
All fields/hessians evaluated at x*. Thus actual finite-R weak coefficient is nonzero if limiting F2 nonzero, or its distributional curl nonzero (locally uniform convergence of vectors). No exchange of a-derivative and amplitude tail of actual ρ_a. For visible full E, x*=e, Q_V gradient, so only first term matters for curl. For fewer observed modes, graph derivative d y*/de=−H_hh^-1 H_hV, hence Q_V(x*)=∇_e Q(x*)+H_Vh H_hh^-1 Q_h. The curl-relevant vector is D_h(β−∇S)_V H_hh^-1 S_h−H_Vh H_hh^-1 Q_h. This hidden-even thermal graph term must stay. Holding transformed hidden coordinate fixed is not same camera.

The coefficient is explicitly actual passive transport functions S,Q, not finite-drive weak-series extrapolation. Prior A fixed-drive large-tail numerical curl ledger is unavailable in this workspace; without matching its specific coefficient formula/geometry, cannot declare listed values equal to the above or assert nonzero weak camera projection. This provides a rigorous route to check those coefficients using finite-R transport Sylvester derivatives (no physical sampling). A fortiori not proof of a-uniform or fixed h=.004 sign. 

## 3. R3 original A strict weak g² current nonzero (independent exact rational source)

Now choose original A real cosine rays with a=(1,0,0), b=(1,1,0), c=(1,2,0) and all original sine partners in V. At R3 on plane E_c+s E_b (E_k=√2cos k), retained cubic harmonics include 2b−c=a but no 2c−b, 3b,3c or other hidden legs. Therefore true quartic hidden minimizer y*=0 along entire b,c slice, and H_{hb}=H_{hc}=0 along slice. Note a direction is retained/observed and its quartic flow component begins in order s²; it must be included in transport Taylor. Conditional score transport S is C³ on compact annuli: deterministic quartic flow has both upper/lower |φ_τ|≈(1+τ)^−1/2 on compact initial annuli from homogeneous radial inequality. Hess≥c|φ|², so tangent propagator ≤C[(1+v)/(1+τ)]^δ for δ>0, take δ<1/4. First tangent J=O(τ^-δ), second J2=O(τ^(1/2−2δ)) as variation of constants, third J3=O(τ^(1−3δ)) since D4U constant, D3U linear. Three derivatives of F5 integral then all decay τ^-1−3δ, integrable. This justifies deterministic third derivative needed for exact quadratic Taylor of d=∇_H S; does not require full stochastic C³ convergence.

On slice let d=S_h, w=H_hh^-1 d. Our weak limit component for b,c:
  F2_i = ∂_h β_i·w−∂_i d·w−∂_i Q.
Since ∂_i(.5 d·H^-1 d)=∂_i d·w−.5 w·(∂_i H)w, we may remove gradients along slice and use
  βT_i=∂_h β_i·w−.5 w·(∂_i H)w.
This is a curl-equivalent vector, homogeneous degree1. Translation y→y+π flips b and preserves c (a preserved), giving βT_b odd in s and βT_c even. If βT_c(1,s)=c0+c2 s²+o(s²), and βT_b(1,s)=b1 s+o(s²), then by homogeneity ∂_c βT_b at c=1 is βT_b−s βT_b'=o(s), whereas ∂_b βT_c=2c2 s+o(s). Thus c2≠0 proves nonzero original weak marginal current distribution on full camera domain (a smooth vector with nonzero restricted tangential curl at an interior point).

Independent exact rational calculation supplied in a_R3_weak_tail_exact.py. Set u=6 temporarily, use unnormalized cos b,c basis and β coefficient g=1. At ray x=cos c+s cos b, G=∇U4 has components G_c=α+γ_c s²+..., G_b=γ_b s+..., G_a=γ_a s²+..., with α=3/4, γ_b=γ_c=3/2, γ_a=3/4. Differentiate homogeneous transport G·∇S=β·G:
  H d+D_E d G = R_d=H β+(Dβ)^T G (odd hidden projection).
Write d=d0+s d1+s² d2, H=H0+sH1+s²H2; use homogeneity ∂_c d=2d−s∂_b d. Exact linear coefficients
  (H0+2α I)d0=R0,
  (H0+(α+γ_b) I)d1=R1−H1 d0,
  (H0+2γ_b I)d2=R2−H1 d1−H2 d0−2γ_c d0−γ_a d_a,
where d_a is first directional derivative along visible a from independent single perturbation. Code uses real cosine coefficients on all odd parity planar modes retained, zero and ±p represented explicitly in Fourier coefficient convolution. Nonplanar/sine modes decouple by translation in z and reflection (including differentiated cosine data). The Hermitian transpose source Dβ^T G computed by ambient spatial IBP −18P div(G∇φ) before retaining. Hmat positive, exact rational arithmetic. Results:
- d0 zero coordinate 45/4.
- d1 at (0,1) =126/5.
- d_a at (0,2) =39/2, at (2,2)=57/2.
- d2 at zero −3/20, at (0,2) −39/35, at (2,2) 249/14.
All other odd cosine components zero. Coefficient w=H^-1 d via exact order-by-order linear solves, then βT_c2 from ⟨cos c,Dβ w⟩−3∫φ cos c w² (u=6).
  βT_c2=4518/25 unnormalized cos, u=6, g=1.
Real orthonormal E_k=√2 cos k increases by factor 2 (amplitude and tested direction) and u=1 increases by factor6 (H^-1 scaling). Thus original R3 u=1
  **βT_c2=54216/25 ≠0** (unit g coefficient).
This independently matches previously archived finite-drive A tail auxiliary coefficient, but the argument here uses true passive score derivative tail instead of commuting g derivative with actual fixed-drive Kato remainder. Hence original A camera true passive-base weak a² projected probability current is strictly nonzero at R3. Nonzero full A drift curl on b,c slice is NOT proof that projecting further to only b,c loses no signal: integration over original a mode changes conditional graph and potential cancellation; preserve exact scope. Nor does it prove fixed .004 movie or critical lower, and no assertion about typical-field magnitude. Independent exact code source only.
