# Strict full original R3 true passive closure covariance at h=.004 (signed offspace residual paid)

**New actual full passive propagation result**, not merely Ritz projected entry:
    **〈X_a X_c, P_h X_b²〉_{μ} < −10^-7,  h=.004**
and with independent actual charge spectral lower38,
    **〈X_a X_c, P_h X_b²〉_{μ} < −1.7×10^-7.**
Original R3 r=u=D=1,H=0, 123 original Fourier modes, a=(1,0,0),b=(1,1,0),c=(1,2,0), true passive quartic Gibbs μ and P_h=e^{hLμ}. Complex inner product conjugates first test; quantity real by spatial inversion, and counterpart original closure E[X_a(0)X_c(0)bar X_b(h)²] agrees. This is a true raw passive correlation, **not a time arrow** (passive P selfadjoint), not weak J² directional coefficient and not fixed physical drive Gate D. No physical acquisitions.

## 1. Exact two-sided signed residual identity, actual Gram/M
Use actual μ-orthogonal projection Π onto full 23 original charge-2b quadratic block, Q=I−Π, A=−Lμ. Basis f_i, Gram G and Dirichlet D (diagonal), true SPD M-matrix G interval from fn_history_R3_passive_gram_all. A_L=Π AΠ, coordinates B=G^-1D. True raw Bochner M_ij=〈A f_i,A f_j〉 from same packet, all static degree4 actual certified. Let C=Q AΠ, R_i=C f_i.

Exact selfadjoint Duhamel for U,V in span:
    〈U,P_h V〉 = 〈U,e^-hA_L V〉
       +∫_{s,t≥0,s+t≤h}〈C e^-sA_L U, P_{h−s−t} C e^-tA_L V〉 ds dt.
Derivation P_h V=e^-hA_L V−∫P C e^-tA_L V. Move P to U and expand its own Duhamel; leading finite-space term orthogonal to C, so linear residual vanishes, double term plus. No invariant observation or clamped complement assumption.

From root tirg_actual_R3_signed_ritz_entry/LEDGER.json, actual finite block original closure Ritz upper ≤−5.694902066e−7. Need true full double correction strictly smaller. Entrywise lower/upper Gram G_L,G_U are SPD Z-matrices (strict Gershgorin lower), and inverse nonnegative by M-matrix. Thus G_U^-1≤G^-1≤G_L^-1 entrywise (identity A^-1−B^-1=A^-1(B−A)B^-1). D actual refined P intervals positive diagonal D_L≤D≤D_U. Actual residual Gram
    C* C=M−D G^-1 D (in basis),
hence R_fg upper ≤.010163818781 display from M_U−D_L G_U^-1 D_L. This near-zero signed leading cross term retained instead of bounding by diagonal product.

## 2. Rigorous actual endpoint residual gradients from comparator, no degree6 true covariance matrix needed
Reuse previous fn_history_R3_actual_A_krylov exact source-only Gaussian polynomial Rγ_i=(Lμ+λγ_i)f_i at fixed rational reference m=2.5. Its λγ_i=K_p+K_l+2m, Rγ_i degree2/4 true original convolution including mass mismatch d. A f_i=λγ_i f_i−Rγ_i; since f_i∈Π, **R_i=C f_i=−Q Rγ_i**. Hence actual L² contraction of orthogonal Q and pointwise true relative density Dmax<9.665 (prior exact):
    ||R_i||_μ≤√Dmax ||Rγ_i||_γ.
Gradient projection price, no assumption Q commutes with derivative:
    ||∇R_i||_μ ≤ ||∇Rγ_i||_μ + ||∇Π Rγ_i||_μ
       ≤√Dmax [ ||∇Rγ_i||_γ +√λmax(A_L)||Rγ_i||_γ ].
Last follows true passive Dirichlet energy of ΠRγ_i, ≤λmax(A_L)||ΠRγ_i||², then actual projection contraction. Exact Gaussian derivative computation is Wick orthogonal Lγ eigen sum EγΓ(Rγ_i), already independently source-certified, not differentiating approximate dynamics. Both true density transfer inequalities apply to actual polynomial Rγ and its derivative squared; no active density used.

A_L similar to positive symmetric matrix, coordinate B=G^-1D with nonnegative entries. λmax(A_L)≤||B||∞≤||G_L^-1 D_U||∞=158.561926952 outward. True closure caps:
    ||R_F||≤.219636194, ||R_G||≤.320661255;
    ||∇R_F||≤4.958720763, ||∇R_G||≤7.103151600,
    τ=product ≤35.222545320.
These numerical displays are exact directed upper operations with rational sqrt integer ceilings. For true passive positive selfadjoint A,
    |〈R_F,(P_v−I)R_G〉|≤ v ||A^1/2 R_F|| ||A^1/2 R_G||≤v τ,
by spectral (1−e^-vλ)≤vλ and Cauchy. This pays the cross-time deviation preserving tiny actual leading cross term. No higher moment or uniform large-R spectral assertion.

## 3. Sharper actual Ritz evolution leakage by positive matrix comparison
Let B=B_diag+E, E nonnegative offdiag. B_diag>0. Actual e^-sB sign not assumed. Dyson around positive diagonal damping gives componentwise
    |e^-sB−e^-s B_diag| ≤ e^{sE}−I ≤ e^{s E_U}−I,
where E_U is offdiag upper from G_L^-1 D_U; each absolute Dyson term bounded by dropping diagonal decay and using E≤E_U. In coordinates e^-sA_L f_i=column e^-sB; hence
    C e^-sA_L f_i=e^-sB_ii R_i+δ_i(s),
    ||δ_i(s)||≤ (r^T(e^{s E_U}−I))_i ≤ s ℓ_i, 0≤s≤h,
    r_k=√Dmax||Rγ_k||γ actual upper,
    ℓ_i=(r^T(e^{hE_U}−I))_i/h.
Use positive column series through order8 and geometric tail with true ||E_U||_1; all rational. This improves using individual source norms and actual small offdiag evolution entry, not worst full block operator norm. Numeric h||E_U||_1<.060820; ℓ_F≤.545393, ℓ_G≤.517107.

Expand signed double kernel in §1 using these columns. Initial main term e^-sB_FF e^-tB_GG〈R_F,P_v R_G〉 ≤ R_fg,upper+vτ (positive upper, factors ≤1), v=h−s−t. Cross leakage terms ≤ sℓ_F r_G +tℓ_G r_F +stℓ_Fℓ_G by true Markov contraction. Integrate scalar simplex exactly:
    **full signed correction ≤ h²/2 R_fg,upper
          + h³/6 τ + h³/6(ℓ_F r_G+ℓ_G r_F) + h⁴/24 ℓ_Fℓ_G.**
No absolute norm bound replacing leading signed R_fg. This is an actual full semigroup correction, independent of C* C offdiag sign.

## 4. Exact rational certificate and independent cross-check with root
verify.py replays prior exact original passive Schur, Gaussian residual norms, actual Gram/M intervals, and actual signed Ritz entry. Exact inverse and column expansion via SymPy rationals and directed rational square roots. JSON displays:
  leading cross .8131055024770237e−7;
  cross-time .37570715007782253e−6;
  evolution .30799307358485634e−8;
  total correction .4600976310613735e−6;
  actual full raw pair upper −1.0939257553862653e−7.
Exact outward fraction −54696287769/500000000000000000. Guard full upper<−1e−7 PASS, no charge lower needed. Root independent coarse mixing ledger with same actual residual gradient transfer gives another strict negative bound (less sharp), agreeing.

Optional root independent actual even charge-2b spectral floor38: P_v on residual same charge-even contracts e^-38v and shifted A−38 gradient cap no larger than A energy. Actual B_ii=D_i(G^-1)_ii≥D_i/G_ii≥38 (true Rayleigh bound). In Dyson comparison every diagonal segment also damps at least38, so leakage bound sℓ_i gains e^-38s. Thus **all four upper correction components** may be multiplied by e^-38h<.859. Exact alternating Taylor guard for e^-.152 gives improved full upper −1.742663415182802e−7, outward fraction −87133170759/500000000000000000. Strict <−1.7e−7 PASS. This additional result depends on root actual physical charge gap proof; primary sign does not.

All dependencies hashed in LEDGER.json. Run python verify.py >LEDGER.json; no physical dynamics simulated. Independent true Schur/Gram/Bochner/Ritz dependencies retained, not any active moment. The result proves a raw closure sign for the actual original passive propagation at specified finite frame gap, a missing static/dynamical block in weak response analysis. It does NOT prove nonzero passive time antisymmetry, weak pure-J² full arrow, p_B J_B dominance or critical θ. Gate D unchanged.
