# Actual b,c fixed-gap signed Galerkin compression: residual error is quadratic

True passive finite interacting Gibbs μ, odd neutral sector A=−L≥0; exact original fixed h=.004 signed pair formula in tirg_actual_fixed_gap_signed_schur. Let U be any finite actual odd test span (zero, b±c triangles, or physically independently selected extensions). Projections P_U in true μ Hilbert space, Q_U=1−P_U. No Gaussian eigenfunction assumption, no full gap. Let A_U=P_U A P_U represented by actual Dirichlet Gram, and B=Q_U A P_U (smooth polynomial domain). All matrices/inner products below actual; data acquisition not performed.

## 1. Exact time-simplex bilinear extraction, not lower bound alone

For actual time-dependent odd sources F_a,G_c define
 M_h(F,G)=∫_{a+b+c=h} 〈F_a,e^{-bA}G_c〉 da db.
Let x_F(t)=∫₀ᵗ e^{-(t-a)A}F_a da, zero initial. Galerkin y_F(t)∈U solves ẏ_F+A_U y_F=P_U F_t, y_F(0)=0. Full residual
 r_F(t)=F_t−(ẏ_F+A y_F)=Q_U F_t−B y_F(t) ∈ U^⊥,
and x_F−y_F=x_{r_F}. Similarly G. Fubini:
 M_h(F,G)=∫₀ʰ〈x_F(h-c),G_c〉dc.
The y_F term equals actual finite-dimensional M_{h,U}(P_U F,P_U G). Error =∫₀ʰ〈r_F(a),x_G(h−a)〉da by selfadjointness. Since r_F⊥U, y_G contribution vanishes identically. Thus
 **M_h(F,G)=M_{h,U}(P_U F,P_U G)+M_h(r_F,r_G).**
This identity is exact signed extraction at actual fixed h, not real-frequency extrapolation. The error is quadratic in true residuals (no linear omitted high or low feedback). Using prior agent exact time-simplex spectral fee
 |M_h(r_F,r_G)|≤(∫₀ʰ〈r_F(a),H_{h-a}(A)r_F(a)〉da)^½ (∫₀ʰ〈r_G(c),H_{h-c}(A)r_G(c)〉dc)^½,
 H_t(A)=∫₀ᵗe^{-bA}db≤2(A+t^-1)^-1 and also ≤t I.
This yields a rigorous two-sided bracket even if slow complement remains. For antisymmetric triangle difference in actual C_e(h), subtract signed Galerkin estimates and add the two explicit error products (or keep signed residual difference). No need to claim each arm negligible. u,v reached f,g as actual sources; cannot initialize with unrelated local mode data.

## 2. Endpoint convolution: exact residual atom plus dynamic residual product

For an odd endpoint source E (e f or e g), N_h(E,G)=〈E,x_G(h)〉. Let p_E(t)=e^{-t A_U}P_U E. Duhamel e^{-tA}E−p_E(t)=e^{-tA}Q_U E−x_{B p_E}(t). Then
 N_h(E,G)=〈P_U E,y_G(h)〉+∫₀ʰ〈e^{-(h-a)A}E,r_G(a)〉da,
 and since r_G⊥U,
 **N_h(E,G)=〈P_U E,y_G(h)〉+N_h(Q_U E,r_G)−M_h(B p_E,r_G).**
The exact residual atom fee |N_h(Q_U E,r_G)|≤sqrt(〈Q_U E,H_h(A)Q_U E〉) sqrt(∫₀ʰ〈r_G(a),e^{-(h-a)A}r_G(a)〉da), using split square-root semigroup CS. The second fee is quadratic as in §1. This incorporates endpoint/forcing convolution representation without double counting direct current form.

Stationary w_e endpoint term uses actual A inverse on centered scalars (even for w_e), previous root Schur source bound, or same static Galerkin identity: for sources F,U, Galerkin solutions y_F,y_U, residual r_F=F−A y_F, r_U=U−A y_U,
 〈F,A⁻¹ U〉=〈P F,A_U⁻¹ P U〉+〈r_F,A⁻¹r_U〉.
Probe orthogonality cancels linear errors. Centered finite-R inverse, no assumed critical gap.

## 3. What actual information is necessary

Using nonorthogonal probe basis H_i, actual G=〈H_i,H_j〉, E=〈H_i,A H_j〉=D〈∇H_i,∇H_j〉. For each physically reached source F_t, ℓ_F=〈H_i,F_t〉 and Galerkin coefficient y solves G ẏ+E y=ℓ_F. Complement residual norm:
 ||r_F||²=||F_t||²−ℓ_Fᵀ G⁻¹ℓ_F−2 yᵀ d_F+yᵀ K y,
 d_{F,i}=〈Q A H_i,Q F〉=〈A H_i,F〉−(E G⁻¹ℓ_F)_i,
 K_{ij}=〈Q A H_i,Q A H_j〉=〈A H_i,A H_j〉−(E G⁻¹ E)_{ij}.
All K and G,E are actual static moments of chosen polynomial H_i (A H_i actual polynomial). d_F and ℓ_F require actual reached source moments and not just static field/mass calibration. If only L² norms available, explicit t-factor H_t≤t I is conservative but rigorous. If actual residual high conditional-centered, use actual safe high directional negative norm instead; cannot presume this for arbitrary finite probe remainder containing other odd slow modes. The sign of the Galerkin part is then protected if absolute true residual product smaller than its magnitude. The weak pure J² vs Jp comparison needs independent physical residual and target normalization. No claim these required moments are paid from existing archived data; no new acquisition.

This is a concrete testable finite-h signed certificate, not a new Gate D proof or changing gate. It is exact for arbitrary actual passive source function trajectories with form-domain conditions. For full fixed drive and critical scale need separate uniform proof.
