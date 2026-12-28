# Actual Q2 high-index form energy, conditional dual smoothing and limitations

范围：真实固定物理 drive 的 stationary finite sharp Fourier Galerkin ρ。No actual physical acquisition, confirmation, Phase04 or Gate D. Parent's quartic high-row signed weak L4/3 (extra D^-3/8) is the target; do not identify Gaussian inverse with actual inverse.

## 1. Exact actual 2-form real energy (all physical Hessian preserved)

Let Q2 ω=L ω+Db^T ω+ω Db. For real skew matrices ω, norm²=½EρΣ_ij|ω_ij|², let z_j(x) be spatial real bandlimited field whose Fourier coordinate vector is j-th column ω. Then Σ_j E||z_j||²=2||ω||². Stationarity of ρ gives Re〈ω,−Lω〉=||∇_X ω||² in this form norm (same for L†). Skew part of Db drops from real energy. For physical b=−Kφ−rφ−uPφ³/6+gP|∇φ|²+H e0 we have exact
 Re〈z,−Db z〉=||∇_sp z||²+r||z||²+(u/2)||φ z||²+g∫Δ_sp φ |z|².
Proof active derivative 2gP(∇φ·∇z), integrate z against it by periodic IBP. No sharp Lp needed in quadratic form. Thus full 2-form energy
 E2(ω)=Re〈ω,−Q2ω〉=Re〈ω,−Q2*ω〉
 =||∇_Xω||²+Σ_j Eρ[||∇_sp z_j||²+r||z_j||²+(u/2)||φ z_j||²]+g Eρ∫Δφ Σ_j|z_j|².
Full quartic Hessian **positive**; do not commute it with Fourier weight and lose sign. For Fourier index tensor, energy K_#=K_i+K_j (on i<j). Let high index |k|≥η R; H=entries with at least one high index, L=complement; P_H,P_L constant projection in coordinates commuting with scalar L. K_#≥9η²R² on H, ≥18η²R² if both indices high. Mass term 2r||ω||², r may negative O(R²), not uniform.

Active term is a genuine indefinite multiplication potential on spatial columns. To absorb globally, one would need e.g. signed deterministic weighted Bernstein
 |∫Δφ z²|≤C√Kmax ||φ z|| ||∇z||.
Then Young with ε yields cost ε||∇z||²+C²g²Kmax/(4ε)||φz||²; optimized simultaneous positive coefficient exists if C² g²Kmax/(2u)<1, i.e. C²<61.728 with physical g²Kmax/u=.0324. This is NOT a consequence of ordinary Bernstein. A stronger product weighted derivative estimate ||z∇φ||₂≤C R||zφ||₂ would suffice but general real trig polynomial P'Q product derivative result includes sharp logarithm: Erdélyi–Szabados, 2002, On a generalization of the Bernstein–Markov inequality, primary source https://www.mathnet.ru/php/archive.phtml?jrnid=aa&option_lang=eng&paperid=868&wshow=paper . Thus can't assume universal weighted derivative O(R) with constant independent of degree. It does not disprove weaker signed Δφ test, which may exploit cancellation. I did not prove uniform signed inequality.

## 2. Actual quantitative high-form coercivity conditional on fourth-moment flatness

Root actual stationary moment E||KX||²≤210.96 R⁵ for physical envelope |r|/R²≤.17 etc. Define spatial density Z_ω(x)=Σ_j |z_j(x)|² and
 M_ω = (Eρ∫ Z_ω²)^{1/2}/(2||ω||²)
where norm positive, i.e. state×spatial L4-flatness ratio for tensor columns. No Gaussian approximation. Cauchy
 |g E∫Δφ Z_ω| ≤sqrt(.0012×210.96) R² (E∫Z_ω²)^{1/2} <1.0063 R² M_ω ||ω||².
For support entirely H (at least one high entry),
 E2(ω)≥||∇_Xω||²+Σ quartic positive+[9η²−.34−1.0063 M_ω]R²||ω||².
Both-index-high replaces9 by18. At η=.75, positivity if M_ω< (9*.75²−.34)/1.0063≈4.6929. This is actual true ρ necessary pricing interface; no sector assumed, all active contribution kept. For all high forms inverse one needs this or stronger form inequality on full relevant domain (not established). Some low∧smoothed reference high row has bounded fourth moment from E Q²=O(R⁴), E Q=O(R²), g²~R^-1 and smooth fixed-p order0 multiplier L4 estimate; however M also needs norm lower, and actual inverse solution not known to lie in this low-flatness class. Thus not uniform true high block coercivity theorem.

For low-low fixed finite spatial index set, |∫Δφ Z_L| uses only φ modes in fixed sum/difference finite set. g² E∑low K²|φ_q|² ≤C g² E Z =O(1), so low-active block expectation bounded by C (E||ω_L||_F⁴)^1/2. But low mass r and quartic conditional curvature are still actual critical problem; cannot replace r+uE Z/2 with matched Gaussian m. For full ω high+low, cross active terms need explicit sector pricing or signed cancellation, and high moment bound for pure ω_H alone does not handle offblock.

## 3. Schur block and what actual specific low dual requires

A=−Q2, block A_HH=P_H A P_H etc. If actual high compressed form sector proven
 Re〈ω_H,A_HH ω_H〉≥γ R²||ω_H||²+...,
 high inverse bound ≤1/(γ R²) (with closed invertibility/domain or accretive form representation). Actual dual A*Ψ=F obeys Ψ_H=(A_HH*)^-1(F_H−A_LH* Ψ_L). Positive quartic offblock obeys exact Cauchy |〈H,Q_quart L〉|≤√(E_quart(H) E_quart(L)) by pointwise positive Hessian; retain full Hessian rather than absolute norm. Active offblock not sector controlled. For fixed individual low input coordinate p, actual Db_active low→high norm²≤4g² K_p Σ K_q E|φ_q|²=O(R²) (norm O(R)); reverse high→low norm² O(g² E||KX||²)=O(R⁴), norm O(R²), orientation matters since Q2 uses Db^T and adjoint Db. Quartic low-high column norm²≤u² E Q/4=O(R⁴). Hence actual coupling not negligible by naive high K.

Crucial logical obstruction: even generic uniform high block coercivity ∼R² provides usual D^-1 inverse only, **cannot** imply extra D^-3/8 beyond D^-1 for arbitrary forcing. In Gaussian Q_G2, a high row neutral linear-in-field monomial X_(p−q) is exact eigenfunction rate D_pq; inverse =1/D exactly. Thus no stronger rate decay universally even reference. Required extra spatial L4 regularity must come from nature of specific low-source dual (or signed test), not simply claiming high K dominance.

A sufficient actual low-source route instead is uniform full energy
 Re〈ω,Aω〉≥c R²||ω_H||²−C0||ω_L||² + optional config energy,
 and true low response ||Ψ_L||≤C||F_L|| for F_H=0, bounded F_L. Then energy identity for A*Ψ yields cR²||Ψ_H||²≤〈F_L,Ψ_L〉+C0||Ψ_L||²=O(1), so ||Ψ_H||=O(R^-1). Spatial inverse-Fourier row L4≤C R^.75 ||row||2 (smooth reproducer, input bandlimited) → O(R^-1/4), sufficient for previous actual F_R=L4/3 preconditioned quartic row signed pairing. For complex anti-sym real representation same. If actual dual uses a rate-preconditioned row instead, check preconditioner placement exactly before applying. Existing bounds supply at best massive low penalty C_R=O(R²), not C0; true low sector/mass renormalization and active form M_ω needed. Thus condition is explicit, not proved.

Finite time analogue: if E2(ω)≥cR²||ω_H||²−C||ω||², along actual ω_t=e^{tQ2}ω0 (same for adjoint), derivative ½d||ω_t||²/dt=−E2(ω_t). Gronwall and integration give sup_{t≤T}||ω_t||²≤e^{2CT}||ω0||² and ∫_0^T ||ω_H||²≤C_T R^-2||ω0||². Consequently ∫_0^T (E||high row||_{sp L4}²)^{1/2}dt≤C_T R^-1/4||ω0||. This directly supplies signed high quartic residual payment in time-integrated actual dual transfer, if coercivity holds. Terminal exp(T Q1*)v in exact Lie-Hodge identity remains separate and cannot be assumed small. Uniform actual time normalization still needs true dynamic low relaxation, not this high-row estimate.

## 4. Exploratory deterministic weighted active ratio fixture

For 1D real trig polynomials of degree R (subclass of 3D sphere), maximize signed ratio squared
 C(z)² = sup_{φ} |∫ φ'' z²|²/[R²||φz||₂²||z'||₂²].
At fixed z, eliminate φ exactly as finite positive weighted Gram B: C(z)²=ℓ^T B^-1ℓ/(R²||z'||²), ℓ_i=〈e_i'',z²〉. Deterministic dense spatial quadrature n=8R+1 is algebraically exact in floating point for products up to4R; search z via fixed 8 L-BFGS-B initializations. Nominal maxima for R2/4/8/12 ~10.02557812, each z dominated by constant plus single highest harmonic (normalized constant −.78254, oscillatory amplitude norm .62260). This suggests the signed inequality could have small uniform constant despite general product derivative logarithmic theorem, but is NOT a rigorous maximum or even proof of general 1D bound, no evidence for 3D. It is pure deterministic numerical math, no physical sample. Do not claim threshold proves actual coercivity. A possible future targeted extremal analysis is signed functional of z² rather than stronger weighted derivative theorem.

## 5. Current conclusion

Actual exact energy plus conditional high coercivity and appropriate actual low-dual/finite-time regularity criterion established. All retained physical quartic Hessian and active sector prices; no Gaussian inverse assumption. Actual stationary high moments furnish nontrivial C=.5031R² active multiplication estimate weighted by form flatness, but unknown dual flatness/low critical compensation/uniform coercivity. No generic extra smoothing from K alone. Need actual true Q2 semigroup or low test-specific sector/gradient estimate and terminal projection. No new physics data nor Gate D claim.

## 6. Subsequent audit: actual reference current row lower and flatness implication

Root ACTUAL_REFERENCE_CURRENT_ROW_LOWER_ZH.md is consistent: true Fisher E b·w=I=−E div b (stationary entropy cutoff conditions), active trace strictly0; v orthogonal true gradients, so total Eb² bound improves to223.352R⁵. Each translation-symmetric real UV annulus J stationary noise injection N_J=−E X_J·b_J gives E Z_J≥N_J²/Eb²≥cR. Fixed p shifted I_p contains symmetric inner annulus. Reference S^sm row coefficient c_pq same sign and |c|≥g/2 for a fixed high fraction inner sphere. Test F_p=½Σ_(q∈I) Xq X_(p−q), real ψ=√2 Re F_p, f=√2 Re Xp. Translation removes charge 2p; true weighted integration by parts with reference antisymmetric tensor (not unknown true v) gives |〈ψ,V_ref·∇f〉|≥g M_I/2, E||∇ψ||²=M_I. Hence true Dirichlet H^-1 squared ≥g² M_I/4, rigorous positive uniform; same implies reference tensor row L²²≥this lower. No assumption true current equals reference.

This additionally assures bounded flatness ratio for explicit smooth reference high row/rank-two form: ψ_row=g M_{p,R} φ with smooth frequency multiplier, E||ψ_row||4⁴≤C g⁴ E Q=O(1); reference L2² lower above uniformly >0. Therefore M_ref=O(1), strengthens earlier unknown denominator. But threshold for coercivity (e.g M<4.69 at η=.75) cannot be inferred from very conservative constants: annulus outer b<.75 count coefficient at most1.767, global drift bound223.352 gives c from this proof at most .014, corresponding available lower g² M_I/4 ~4.2e−6, very small compared actual fourth upper. Also reference row isn't actual inverse solution. Thus no quantitative action on actual Q2 high block or terminal; actual true current may cancel reference. Low form splitting still needs true low curvature and active sector; reference H^-1 bound is not movie score lower.
