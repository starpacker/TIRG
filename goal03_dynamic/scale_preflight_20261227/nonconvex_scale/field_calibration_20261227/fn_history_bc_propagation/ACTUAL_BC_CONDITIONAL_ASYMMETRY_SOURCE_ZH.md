# b,c 实际不对称传播源：有号条件均值、thermal 方向递减系数与物理 mass-score 欠款

原 M1 true fixed-drive 3D Galerkin，原五帧 h=.004，A 的 b,c 与 B 的 b,d 同真实共用边缘。仅数学，不新增物理积分或大图。承接 ACTUAL_BC_WEIGHTED_SIGNED_PROPAGATION_ZH.md 的 weighted one-arm finite-gap upper 和 fn_field_conditional_mass_ward/ACTUAL_CONDITIONAL_MASS_WARD_AND_MOMENTS_ZH.md。目标是其中 actual asymmetry propagation source A_f,A_g，而非重写定义。以下严格费用仅某些 signed/thermal directions，不宣称支付完整 A_f。

## 1. 真 R-even conditional low source 的 exact signed cancellation

沿用 actual bσ=b0+σb1, ρσ,ρ_s,d，V_s,V_a div_ρs-free, E=b0−∇logρ_s=−P_grad^(ρ_s)(d b1)。Pure odd reference Kσ=Δ+(∇logρ_s+σ V_a)∇，stationary ρ_s。实际与参考的 drift discrepancy
 δbσ=(1−σd)E+σ∇d, Q=b1−Va=∇d−dE.
定义 C=Vs−dVa=(1−d²)E+d∇d。对于原 R-fixed visible X_L (e.g. b,c camera powers), d R-odd, E R-even, ∇d odd in vector sense. ρσ=ρ_s(1+σd)，且 Eρ_s[d|X_L]=0。Therefore
 **E_{ρσ}[δbσ·∇F|X_L]=E_{ρ_s}[C·∇F|X_L]**
for any low-only smooth real F (R-even), exact from (1+σd)δ=(1−d²)E+σ∇d+d∇d (odd term cancels). Same for joint before integrating visible. For S=|X_k|² one mode, weighted solenoidal Vs implies Eρ_s[Vs·∇S|S]=0 by true radial no-flux/finite integrability. Thus
 **E_{ρσ}[δbσ·∇S|S]=−E_{ρ_s}[d Va·∇S|S].**
This is observed conditional scalar *signed* source, explicit d times irreversible Va; not absolute propagation cost.

At finite h unchanged, for R-even normalized power f and any s with admissible domain,
 μσ[δbσ·∇K_s^σ f]=μσ[(Lσ−Kσ)K_s f]=−μσ Kσ K_s f
 =−σ μ_s[d ∂_s K_s^σ f].
Integrate s∈[0,h]:
 **∫ μσ[δbσ·∇K_s^σ f] ds = −σ μ_s[d(K_h^σ f−f)] = −μ_s[d q_h⁰].**
Here reference raw p/q=(K^+ f±K^- f)/2, q_h⁰ forced by actual Va (pure solenoidal odd reference) and terminal q0=0. This is a genuine finite-gap source mean in constant dual direction, exactly density parity × odd dynamics rather than naked current. But A_f in previous upper is L² norm INTEGRAL, controlling all duals including centered hidden fluctuations, not only this signed mean. Cannot replace A_f by |this expression|.

## 2. True δ on thermal corrector has explicit R^-1/2 relative physical mass factor

For any real H independent of σ, equal-arm square identity (same actual states evaluated pointwise)
 ½ Σσ Eρσ |δbσ·∇H|²
 =Eρ_s[(1−d²)|E·∇H|²+|∇d·∇H|²].
Cross vanishes algebraically (not a statistical independence assumption). In particular high-shell thermal quadratic A_I=Σ a_q |X_q|²/K_q, real symmetric a_q∈[0,1], high |q|≥ηR, constant η∈(0,1). True pointwise ||∇A_I||≤2√Z/(9η²R²). Since u=R/3,
 **(u/2) sqrt(½Σ ||δbσ·∇A_I||²_{ρσ})
 ≤ [1/(27η²)] R^-1/2 [Eρ_s (Z/R){(1−d²)||E||²+||∇d||²}]^1/2.**
This is explicit strictly decaying relative coefficient of **actual asymmetric generator** on a high thermal corrector, no Gaussian replacement or conditional gap. Weighted global defect on RHS not yet physical p_R or uniformly bounded; can be +∞ if stronger weighted moments unpaid. This direction is not by itself A_f,A_g: K_s powers have nontrivial projected high dependence, and their coefficient on u A_I plus leftover gradients has no certified uniform bound. Orthogonal projection in ρ_s against A_I does not commute with δb∇, and small projected source does not upper bound full residual norm.

Attempt moving low derivative to high A_I by stationary weighted IBP: for low test F, div_ρs C=−Va·∇d, so
 ⟨A_I,C·∇F⟩ρs = −⟨F,C·∇A_I⟩ρs +⟨A_I F,Va·∇d⟩ρs.
First term exposes high gradient R^-3/2 after L² bound with EZ=O(R). Second term is true mixed parity-current (not gradient-only mass), not paid by this integration. This is concrete obstruction to claiming whole source paid from high corrector alone.

Related field-agent true high conditional thermal Ward for combined T_I (actual Z_I+r_eff A_I+centered quartic and active):
 T_I−μT_I=−(1/2)L A_I.
For arbitrary propagated test G (not necessarily low-only) exact extension of stationary IBP
 Cov(T_I,G)=½ μ Γ(A_I,G)+½ μ[A_I v·∇G].
As μ v∇G=0, true Dirichlet dual norm plus direct gradient:
 (u/2)|Cov(T_I,G)|≤[2/(27η²)] R^-1/2 [||∇G||₂+||v·∇G||_{H^-1(ρ)}]
 (using EZ≤16R, actual ∇A_I coefficient, not passive/reference current bound). This extends low-only signed Ward to propagated powers in the true stationary arm, but Γ term no longer zero. It controls *combined* T_I, not high Z_I individually, nor conditional phase response (y³)_k/(low amplitude), nor actual δbσ. Need genuine thermal-source matching/projection of δ on K_s powers, conditional high counterterm feedback and true current inverse. Cannot use observed scalar mass response or uniform bare r_eff as that proof.

## 3. Strict actual reversible subclass obstruction: zero conditional source mean ≠ zero source norm

Same actual finite quartic Fourier family, pure λ-gradient perturbation as mathematical physical control bσ=−∇U+σλ∇Fλ with Fλ=∫φ|∇φ|². For finite λ with u>0 stationary Gibbs ρσ∝exp(−U+σλFλ), full support/coercive, normalization equal by R. Actual d=tanh(λFλ); v±=Vs=Va=0. Reference K=S_s. Actual discrepancy
 δbσ=(σ−d) λ∇Fλ.
Choosing f=S_k, on admissible field φ=X0+X_k e^{ik·x}+bar X_k e^{-ik·x}, Fλ=2 K_k X0 S_k. ∇Fλ·∇S_k=4 K_k X0 S_k ≠0 for nonzero fields; polynomial nonzero implies ||δbσ·∇S_k||_{ρσ}>0 by full support for λ≠0. Yet condition on R-fixed low S or visible X_L erases d mean EXACTLY; §1 radial signed δ conditional mean is0 since Va=0. True movie direction arrow zero (reversible), but absolute asymmetry-source norm nonzero at t=0. Hence no inequality bounding A_f-type source norm solely by observed conditional parity mean or scalar conditional high mass. This is actual reversible subclass of physical parameter family, not a synthetic example nor numerical integration. Does not imply A_f cannot scale with independently true physical p_R; proves conditional mean alone insufficient. In full weighted propagation upper it is multiplied by vσ=0, preserving correct null limit.

## 4. Exact link to independent physical mass responses, not scalar susceptibility

For genuine physical gradient probe M* (e.g. spatial mass potential −½∫χφ² or uniform field) add +η∇M* to actual drift. True stationary response scores χ_{η,σ} satisfy Lσ† χ=div_{ρσ}(∇M*) at η=0 (actual finite-R domain). Difference of sources cancels Laplacian:
 **∇d·∇M*=(1−d²)/2 [L+†χ_{η,+}−L-†χ_{η,-}].**
For mathematical mode-selective M*=S_k/P_k same identity, but do not label it the original uniform physical mass control. This supplies an exact physical response residual metric for parity-gradient component. Scalar covariance susceptibility of M* and ordinary response Gram, even if positive/independently calibrated, do not bound these true generator-applied score differences. In reversible subclass of §3, χ±=M*−μσM* (for M* R-even means identical), yet L±† differ and parity gradient nonzero. Hence even equality of physical score functions at potential level does not pay actual source norm. Need quantitative true weighted directional score residual difference across R and E=−P_grad(d b1) acting on actual propagated powers, with independently matched p_R; neither bare d nor global E automatically physical p_R.

## 5. Status for original b,c fixed h

Exact asymmetry source mean and initial radial conditional mean preserve d×physical irreversible flow; high A_I actual generator direction has R^-1/2 relative physical mass coefficient, and propagated combined T_I covariance same. They are genuine directional progress, but A_f,A_g full norm from original Kσ powers and actual vσ directional J scale remain unpaid. Root's new static cubic average bound |M_bc|≤1.9577e−4 can constrain tangent but not finite h signed propagation remainder. Need actual σ-conditioned variance or signed dual transport, independent physical λ/J calibration, and true high-shell phase residuals. Pure-gradient example excludes upgrading conditional mean to full source. Gate D not passed; no new physical integrations or large graph stream.
