# True passive critical-scale high-index 2-form Schur and anisotropic mixed thermal residual

Original sharp Fourier model at physical R, u_R=R/3, engineering K_k=9|k|²; true interacting passive Gibbs with possibly negative r_R. Mathematical safe high index split only; no physical simulation, no Gaussian replacement, no Gate D. The weighted Hodge trial from R3 joint A control uses actual a_mu cross polynomials; this note isolates what extends to a critical family and what remains unproved.

## 1. Full actual two-form index Schur; safe condition stronger than scalar conditional gap

On weighted 2forms A2=dδ+δd=−L0+Hess U^[2]. Decompose coordinate index space E=L⊕H (not conditional function projection), wedge index sectors E_LL=Λ²L, E_M=L∧H, E_HH=Λ²H. The scalar differential operator −L0 acts identically on all coefficient entries, commutes with these fixed projectors. Bare Hess2 diagonal K_i+K_j+2r_R. Quartic H=(u_R/2)P M_{φ²}P≥0, its wedge lift F=H^[2]≥0 (sum on each slot). In physical normalized coordinates divide by R², φ=√R ψ, so H/R²=(u_R/R)/2 P M_{ψ²}P, and −L0/R² is reversible physical diffusion with coefficient R^-3. No negative mass hidden by normalization.

If min_H K +2r_R≥η R²>0, then high index block W=M⊕HH has A_WW≥η R² on actual form domain (HH min≥2 min_H K+2r still larger). This is stronger than safe scalar high conditional Hessian min_H K+r_R>0; if latter alone known, cannot assert wedge one-high gap. For negative r_R≥−CR² choose sufficiently outer safe H only where stronger inequality holds. Full A2≥0 by Hodge even though bare low block can be negative; inverse/Schur on appropriate range, use z>0 regularization then limit if needed.

Exact low Schur S=A_LL−B* A_WW^-1 B, B=A_WL. For low v set w=A_WW^-1 Bv. PSD quartic block on (v,−w) gives
  <v,(S−A0_LL)v>=<v,F_LL v>−<w,A_WW w>
                         ≥<w,A0_WW w>≥ηR²||w||²,
where A0=−L0+bare Hess2. Thus actual high-index transport paid by effective-minus-bare low form, not by scalar high density assumptions. When critical r negative, A0_LL can be large negative, so energy <v,Sv> alone does not bound w small unless actual low norm/gap controlled. High residual ε=(0,ε_W) has exact full dual
  <ε,A2^-1 ε>=<ε_W,A_WW^-1 ε_W>+<B* A_WW^-1 ε_W,S^-1 B* A_WW^-1 ε_W>
(regularize z as needed). Direct term ≤||ε_W||²/(ηR²), low feedback cannot be dropped. This is exact obstruction to applying high-index coercivity to full operator dual without paying low reaction. If ε=dR exact closed, full dual ≤||R||² by Hodge, but splitting index projection may destroy closure; not independent shell gap control.

Furthermore Hess lift acts on ONE index at a time. Exact A_LL,HH=0; hence high-high source reaches low-low only via two mixed transfers. Eliminate HH, set C_M=A_MM−A_M,HH A_HH,HH^-1 A_HH,M, its lower ≥ηR² (min over high lift). Effective low source from D_HH is +A_LM C_M^-1 A_M,HH A_HH,HH^-1 D_HH in Schur RHS. The zero-transfer part of H=(u/2)Z*I+nonzero-transfer is scalar on one-form coordinates, scalar u Z on two-form, and creates NO off-diagonal index edges even if Z random. Thus only nonzero-charge φ² transfers feed mixed/HH source. Two high denominators alone do not ensure smallness: each quartic off-diagonal scales nominally R², same as high gap; actual directional moments required. Direct high source for low-supported linear reference P_C has mixed LH Hess residual only, no HH, scalar −L residual retains LL indices.

## 2. Exact actual expectation cancellation of charge-independent leading high mixed primitive

Use only algebraic Gaussian reference primitive M=A2γ^-1 dV_J, not assuming true μ Gaussian. Its linear complex Fourier coefficient m_ij X_{−i−j} with
  m_ij=2(K_j−K_i)/(K_i+K_j+K_{i+j}+3m_R)
when all retained, m_R reference positive mass. Reference denominator safe high, m_R/R² bounded in following estimates. Let Q be ANY actual low-index antisymmetric form (including polynomial reference P_C; or s_J P_C true passive score weight for weak JJ projection); no conditional independence. Exact contribution of high mixed M to true quartic Hess cross (Hermitian convention, 2form metric half full Frobenius) is
  T_H=(u_R/2) Σ_{j,k∈L} Σ_{i∈H} m_ij Eμ[X_{i+j} (φ²)_{k−i} Q_{kj}].
Indices i+j required retained; φ² is ambient product, as in actual Hess compression. Q_{kj} may be field-dependent; integrability appropriate to true form domain; real part as needed. This formula follows from sum over the two slots and antisymmetry, no extra factor two.

Change x=i+j, q=k+j, zero-extend m and masks. Since Q_{kj}=−Q_{jk}, exact symmetrization:
  **T_H=(u_R/4) Σ_{j,k∈L} Σ_{x retained}
    [1_{x−j∈H}m_{x−j,j}−1_{x−k∈H}m_{x−k,k}]
    Eμ[X_x (φ²)_{q−x} Q_{kj}].**
Thus charge-independent high leading m0(x) cancels identically on common support. This is a real signed algebraic cancellation of isotropic leading thermal source even with true interacting moments, not triangle inequality or Wick. For fixed finite low j,k, m0(x)=−2K_x/(2K_x+3m_R), exact
 m_{x−j,j}=(−2K_x+36 x·j)/(2K_x−18 x·j+2K_j+3m_R).
On common safe outer shell x=O(R), derivative difference O(R^-1); if masks differ, O(1) coefficient supported fixed-width shell boundary of O(R²) lattice count. For linear low Q=p_{kj}X_-q, crude true moment |Σ F|≤√(P_q E Z Q4), with Z=||φ||² and actual polynomial moment E Z Q4=O(R³) in physical envelope. Then bulk absolute u_R/R times this =O(R^1.5√P_q), gains R^-1 vs uncombined but not normalized pJ bound. For weighted Q=s_J P_C need true joint weighted norms instead, no factorization.

## 3. True Gibbs Schwinger-Dyson isolates scalar and signed anisotropic debt

For high x not in fixed measured q, conditional derivative actual Gibbs gives, for differentiable Q,
 (K_x+r_R) E[X_x (φ²)_{q−x} Q_kj]
  =2 E[X_q Q_kj]+E[(φ²)_{q−x} ∂_{X_-x}Q_kj]
      −(u_R/6)E[(φ³)_x (φ²)_{q−x} Q_kj].
This is exact true passive IBP; no Gaussian. Low-supported polynomial Q has derivative zero for high x; for Q=s_J P_C, derivative includes actual high gradient of static score, a genuine JJ-specific residual. Separate scalar piece 2 E[X_qQ]/(K_x+r_R), sextic/weighted higher moment and derivative pieces. These latter can have either sign and must combine with other Hodge/second-score sources; current note does not pay them.

For scalar piece only, on symmetric common shell replace shifted masks by H, then pair x↔−x. O(R^-1) first-order term linear x·(j−k) is odd; denominator K_x+r even; pair residual O(R^-2) uniformly with r_R/R² bounded and high gap positive. R³ lattice count times 1/R² denominator gives summed O(E[X_q Q]/R). Multiplying u_R∼R leaves O(E[X_q Q]), not automatically smaller than low physical response. This stronger scalar volume cancellation cannot be extended to full weighted expectation without further analytic symmetry.

Sharp outer mask loss remains. If H is shell αR<|i|≤R, low shifts fixed, physical r_R/R²→r̃, m_R/R²→m̃ (9+r̃>0, m̃≥0), leading m0 on outer surface →−18/(18+3m̃). True geometric prior tirg_uv_multishift_boundary count gives difference outer lost strip −πR²(|j|−|k|)+o(R²). Inner shell boundary total count difference zero because shifted inner balls remain fully inside outer ball; weighted even radial f has variation O(R^-3) across fixed strip, so contributes O(R^-1) before scalar u factor (stay near safe boundary, no extension to unsafe center). Outer scalar coefficient then tends
  −2π m0/(9+r̃) (|j|−|k|) E[X_q Q_kj]
in the sum before factor u_R/4 (interpret as asymptotic coefficient multiplying field expectation, not fixed deterministic P_q across R). Common-shell scalar bulk O(R^-1) and boundary variation O(R^-1)+o(1) as above. This is anisotropic in low charge magnitude, not absorbable into common scalar thermal mass without additional projected cancellation. In JJ with factor g_R², u_R g_R²=.0004 exactly, so this reference scalar surface component can have order same as low physical score-current overlap; it cannot be dismissed purely by high-shell coercivity. It may cancel with true sextic and high score derivative terms or other operator insertions; no full actual sign or lower claimed.

## 4. Specific remaining critical proof

The actual full N−M (weighted Hodge residual) is not controlled uniformly by the reference primitive algebra. Need bound true low Schur reaction of high residual, and signed combination of actual higher-moment/score-gradient terms with above anisotropic boundary on original reached J² vs Jp test. Existing safe-shell conditional Gibbs Schatten theorem at x=0 pays certain true high conditional traces, not full critical low-index effective operator or active fixed-g conditional measure. Current derivation isolates genuine isotropic cancellation and exact anisotropic residual; does not assert critical gap, hidden score norm, or pure J² negligible. No new physics.

## 5. Nonlocal quadratic vertex identification of the actual SD scalar surface

The deterministic scalar boundary coefficient above is not an arbitrary directional tensor: it has the exact exterior curl form of a distinct radial nonlocal quadratic vertex. Define dimensionless Λ Fourier symbol Λ_k=|k|, V_Λ=−2P(φ Λφ). In the same complex covector convention as pure J,
  (dV_Λ)_{kj}=2(|j|−|k|) X_{−k−j}.
The Hermitian two-form metric half full Frobenius therefore gives
  〈dV_Λ,Q〉_μ=Σ_{k,j} (|j|−|k|) Eμ[X_{k+j} Q_{kj}].
Consequently leading **scalar SD surface part** on fixed low index support is
  T_H^{scalar,surf}=−[π u_R m0/(2(9+r̃))]〈dV_Λ,Q〉_μ
                    + per-row o(u_R) times actual E[X_{k+j}Q_{kj}],
  m0=−18/(18+3m̃).
If using physically scaled |∇|=√K=3Λ, divide the prefactor by 3. This is an exact identification of the asymptotic coefficient from the geometric lost strip and deterministic actual SD first term; it is not a claim all terms in the full actual operator equals this vertex. Rotationally invariant |k| symbol but distinct mode dependence: in contrast local J curl has K_j−K_k=9(|j|−|k|)(|j|+|k|). Across more than one low pair with unequal sums, these cannot be a common scalar multiple. This nonzero exterior curl is not an isotropic mass or gradient counterterm (though on a single tested pair coefficients can be proportional). The mechanism is tied to sharp outer cutoff boundary; no claim universality under smooth regulator or physical RG eigenvalue.

In weak JJ with Q=s_J P_C or other true static score weighted test, u_R g_R²=.0004 fixed; geometric scalar source can survive scale counting if the actual weighted overlap is nonzero. But exact d(s_J j_J)=ds_J∧j_J+s_J dV_J and weighted Hodge correction also contain score derivative terms. Indeed for true j=δN, s j=δ(sN)+(ds)⌟N, so moving derivative between primitive and score changes which residual contains high ∇s. The actual SD derivative term E[(φ²)_{q−x}∂_{X_-x}Q] and sextic term are not separately small; cannot assert this scalar vertex persists or is canceled in full original projected current. Need actual signed combined overlap. In particular no new physical counterterm introduced or fitted here. This identifies a possible operator-mixing mechanism in one true-passive expectation ledger, not proof of pure J² domination or failure of Jp.

Geometric standalone verification: root `tirg_actual_sharp_uv_nonlocal_surface/REPORT_ZH.md` derives sharp fixed integer translation loss πR²|j|+O(R) by lattice-line counts and radial weighted difference −πF_R(1)(|j|−|k|)+O(R^-1), with exact count checks through R128. Applying that geometry to the scalar SD term above gives the displayed coefficient (stronger O(R^-1) geometric remainder when radial parameters uniform). The weighted scalar factor E[X_q Q] remains an actual expectation, not selected by the geometric check.
