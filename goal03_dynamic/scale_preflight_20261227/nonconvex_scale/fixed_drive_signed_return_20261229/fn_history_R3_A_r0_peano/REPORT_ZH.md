# 原 .004四时距 Peano r0：真实电荷张量 Poisson 试探与低阶残量精确消除

Original actual R3 passive r=u=1,H=0,K=9|k|², original A endpoints F=X_a X_-b² (charge −c), G=X_c (charge c), h=1/250; original shifted physical tangent as Agent3. No new physical integration, confirmation or Git write. Scope only no-insertion r0 in their true fixed-gap weak curvature certificate, not full weak A arrow.

Read remote collaborator 3fecffaab3ad62d1cbd11354814c4111b98dee69, TIRG_Phase03_Agent3_FixedGap/gap/curvature.md blob c3b22ce766cb2c1d802d69621cf88bd0329a0ccc, score.md blob 07c7bea92c330c453cf677b7164dbbb58d332247, peano.py blob 8635472c2650f55a1161932253901e0af8f0863e, probe/README.md blob c3694d8f0d5fb760e7226983d3aa6f407fff9f8d. They prove original actual physical weak f''(0)∈[−3.8500,−.9749] and four-lag criterion R≥−b with b<.9749; no .004 exclusion yet. Their exact second density cap ∥ν∥₂<2246 relaxes previous generic K. Budget proposed sdγ N≤.00005 conditional on other J,M bounds.

## 1. New exact charge-tensor primitive, no neutral inverse for initial trial

Let A=−L0 real actual interacting selfadjoint passive operator, P_t=e^−tA. Bω(λ) their scalar Peano multiplier (ω=50), r0=Re[F Bω(A)G−G Bω(A)F]. For each t, set H(s,t)=P_s F P_{s+t}G−P_s G P_{s+t}F. Actual scalar F,G odd field parity and translation charges ∓c. Witten charge shortest-path lower for charge c odd gives rate ≥30. Actual gradients likewise form spectral lower via intertwining. P_s preserves symmetry and true domain; convergence of products in L² follows true L² sector decay and Lp Markov contraction for higher moments by interpolation, including derivatives by gradient domination. Polynomial inputs and finite-R coercive confining potential justify the indicated product domains by cutoff and semigroup smoothing. In particular all integrals can first be taken finite s and then sent to infinity with charge damping (no neutral zero mode needs inversion to define trial).

Product rule A(uv)=uAv+vAu−2Γ(u,v) gives exact
    z0(t)=F P_t G−G P_t F
        = A ∫₀∞ H(s,t)ds + 2∫₀∞[Γ(P_s F,P_{s+t}G)−Γ(P_s G,P_{s+t}F)]ds.
Equivalently with scalar Bω:
    v_tensor=Re∫₀∞[P_sF P_s Bω(A)G−P_sG P_s Bω(A)F]ds,
    N_tensor=r0−A v_tensor
        =2Re∫₀∞[Γ(P_sF,P_s Bω(A)G)−Γ(P_sG,P_s Bω(A)F)]ds.
Mean centered since r0 and Av both center, by actual reversibility. This is a genuine semigroup-defined trial, not yet a fully evaluated polynomial (still must account Bv in M and Bu in J). It can use charge-specific propagation/tensor products and avoids an unknown neutral full Poisson inverse for the first trial. Actual A² part of B has **exact zero residual**: because test supports disjoint, Hess U symmetric, and G linear, Γ(F,AG)=Γ(G,AF); hence
    F A²G−G A²F = A(F AG−G AF).
Thus only exponential Peano filter contributions need tensor trial, and actual λ² high-frequency derivative is not separately charged. The additional constant part of B cancels. This preserves the true passive semigroup and exact signed difference, not approximating by OU.

Diagonal simultaneous spectral notation (for finite truncations first; exact semigroup formula above controls extension) with Φ(x,y)=(Bω(y)−Bω(x))/(x+y) gives tensor primitive coefficients Φ and residual 2ΦΓ. Charge denominator≥60 and gradient residual involves two fewer polynomial degrees than raw r0. For diagonal Gaussian comparator with disjoint F,G analytic coordinates, Γ(F,G)=0, so N_tensor=0 exactly in that mathematical reference.

## 2. First Fréchet interaction source: exact selected rational polynomial, not actual u=1 result

Use fixed comparator γ mass 5/2 and exact actual perturbation A−Aγ=D=(d X + (1/6):φ³:)·∇, d=−3/2+Σs/2, s_k=(K_k+2.5)^−1. All words Wick, exact full sphere and cubic group orbit averaging. Formal analytic variation Aε=Aγ+εD, 0→1 solely for mathematical source expansion, no physical change. First derivative at ε=0 computed by ordinary semigroup Duhamel / polynomial divided differences, finite at each coefficient. No Taylor radius or perturbative approximation at ε=1 assumed.

F,G reference eigenrates λF=52.5, λG=47.5, near shift50. Exact exponential Taylor intervals yield B_F≈+5.6181795864e−6, B_G≈−5.8001349562e−6. Gaussian base r0 coefficient B_G−B_F≈−1.1418314543e−5, sdγ 6.87958e−9. But the first generator Fréchet correction to raw r0 is much larger sdγ .0050675107, with 1512 rank6,79 rank4,3 rank2 orbit keys (constant cancels/center). Thus scalar rates alone do NOT bound actual r0. first_source.py stores exact rational coefficient-middles with outward scalar exp intervals, not physical trajectory measurements.

Tensor residual first derivative (N0=0) is much smaller and lower degree:
    N1 =2 Re Σ_{w∈D F} D_{w,F} Φ[λ_w,λ_F;λ_G] Γ(w,G)
        −2 Re Σ_{w∈D G} D_{w,G} Φ[λ_w,λ_G;λ_F] Γ(w,F).
Here Φ divided difference in first argument, diagonal exact derivative when rates equal. Formula follows by actual differentiated tensor semigroup or by splitting D contributions in numerator and denominator; both give finite polynomials. Γ in complex Wick bilinear coordinates contracts opposite legs. full 48-group averaging commutes with D. Exact selected rational polynomial has only 40 rank4 and 2 rank2 orbit means, no rank6. 
    **sdγ N1 = .00027089692439056 (display), γ mean0**.
This is ~18.7× smaller than raw first correction; still 5.42× target .00005. Scalar coefficient interval rounding vs true derivative has sdγ error≤2.4955e−20 and constant error≤4.398e−20 (rounding.py), so selected rational trial is legitimate. These figures characterize the first-order expansion, not a bound on actual N_tensor at ε=1.

## 3. Exact first-order residual compensation and remaining quantitative criterion

Choose additional neutral polynomial v_c=Aγ^-1 N1 (N1 selected centered rational). Then v=v_tensor+v_c and
    N=r0−A v = (N_tensor−N1)−D v_c.
This cancels the first-order tensor residual exactly in the analytic expansion, modulo explicitly bounded midpoint rounding. D v_c is an exact polynomial, computed by full all-mode Wick enumeration and orbit averaging (not truncated or sampled), 45,898 rank6,531 rank4,10 rank2,1 constant. Exact Gaussian variance saved:
    **sdγ D v_c = .00002152472632498**, γ mean −.00001295416950943.
Actual centered μ norm ≤√9.665 sdγ ≈.00006692, since centering at γ can only be worse than best μ constant. Thus separate actual ν pairing fee ≤2246√9.665*.000021524726325 <.1504. Constant irrelevant because ν centered. This is a genuine mathematical price for one explicit piece of N, not a total r0 PASS.

Sufficient remaining norm condition:
    ||(N_tensor−N1)−μ(N_tensor−N1)||_{2,μ}
       ≤ √9.665 (.00005−.000021524726325)
       ≈ 8.85e−5.
Then true μ-centered N budget matches proposed γ sd .00005. This permits direct μ covariance bounding without needing a global reverse γ/μ density ratio for the semigroup remainder. Together with Agent3 J,M conditions, their curvature exclusion would follow. No bound on this actual higher-order remainder has been paid. Neither can assume formal N_tensor(1)≈N1 nor use shared floating rank discrepancies as error. Exact tensor v and Bv in M also still require actual propagation/residual pricing. The new actual Hodge score error 3.948 can improve M residual control (via explicit gradient score + J trial), but does not automatically improve ν or N enough. 

## 4. Actual charge-aware possible remainder pricing and limitation

All F,G propagation has fixed charge ±c odd. True passive sector L² decay≥30; gradient one-form follows intertwining; one-form L8 contraction bound e^-s by true Hessian≥I. Interpolate to get L4 ≤ e^{−(30/3+2/3)s} ||·||₂^(1/3)||·||₈^(2/3) on the exact charge/parity form. This gives finite controlled tensor s-integrals; derivative matrix Duhamel may use
 P_s−P_sγ = −∫₀ˢP_{s−u}γ D P_uγ du 
             +∫_{u+v≤s} P_{s−u−v} D P_vγ D P_uγ du.
To pay higher-order tensor residual, apply filtered B/Peano combination before mixed gradient contraction, and bound actual signed double Duhamel remainder in L² μ (gradient L4 across the two arms). Taking separate absolute four-time errors first will amplify by h^-2 and is not acceptable as a useful method. Existing true charge spectral gaps and quartet ledgers do not directly protect these high-degree charge-specific polynomial sources and second true semigroup remainder; no huge repeated stream started. Precise unpaid target above, no blanket numerical claim.

Files: first_source.py, FIRST_SOURCE.json, FIRST_ROWS.json, first_tensor_resid.py, FIRST_TENSOR.jsonl, TENSOR_N1_ROWS.json, rounding.py, ROUNDING.json; all deterministic source math. Peano r0 block materially reduced at leading order but not solved. No weak A frozen .004 exclusion or Gate D PASS.

## 5. True two-insertion remainder fallback (negative) and new second-density total cap

remainder_fee.py explicitly computes genuine two-sided Duhamel bound without estimating a true error from a Gaussian simulation. Write
  P_t = P_tγ − ∫Pγ D Pγ + (t²/2) E_simplex[P^{actual}_{θ0 t} D Pγ_{θ1t} D Pγ_{θ2t}].
Apply exact Peano relation R2[Z]=M_h Z(0) to this structured second-and-higher remainder for B(A)f, rather than multiply independent four-lag errors by h^-2. Actual gradient L4 contraction, μ/γ≤9.665, exact Wick Df rank norms, Hilbert Gaussian hypercontractivity show
  ||∇D P_vγ D P_uγ F||4μ ≤25374.884669,
  same G≤9828.239601.
Here upper estimates ||D||8γ≤35.077986, ||∇D||8γ≤125.055225 and for each rank n ||∇Z_n||8≤√(n a_max)7^((n−1)/2)||Z_n||₂, Hessian similarly; actual density factor applied exactly once. M_h exponential coefficient absolute sum<99.933563. Hence true gradient B(A) second remainder upper for F ≤2.535803e6 and G ≤9.821710e5. Clearly not close to required N actual centered residual 8.85e−5 or newer relaxed ~6.79e−4. This deliberately conservative *upper norm* is neither estimated actual errors nor mathematical obstruction to a better signed route. It shows why unsigned two-insertion/product estimates even with Peano filtering cannot pay; actual correlated two-form/Hessian source overlap is the missing certificate. No second large nominal graph started.

New independent useful bound on actual ν without computing its full polynomial Poisson approximation: root true shifted first score trial s_T with ||s−s_T||₂<2.256 has explicit ordinary polynomial terms; convert exactly to Gaussian Wick (score squared norm75.85935216476183 matches reference). For shifted physical V, ν=A^-1 δμ(s V). Bessel charge bound
 ||A^-1 δμ(s_T V)||₂² ≤∑_k Eμ |s_T V_k|²/(K_k+2+9||k||1).
nu_trial_prod.py exactly multiplies all Wick terms (0,1,2 cross contractions), full 10 cubic charge representatives weighted by true orbit counts, no approximation/omission. Weighted γ squared norm71673.88087087042, actual cap sqrt(9.665 × this) <832.302865. This is actual trial *source response norm* bound, not evidence ν≈trial automatically.
For error e=s−s_T use A e=δμ(R_shift) and actual even Poincare:
 ||e||4^4≤||e||2^4+2||e||4²||R_shift||4².
Exact rank 0/2/4 direct Hodge residual from root LEDGER_SHIFT; shift α reduces constant (rank0 sign from d>0,c(k,0)≤0), Gaussian kurtosis upper15/639 for ranks2/4 follows product Wick tensor contraction, actual density factor. Directed upper ||R_shift||4<20.045881, e4<28.349725. Agent3 exact Gaussian trace-of-quadratic moment method for weighted V (source copied exact remote score.py, m=2..6) gives m6 weighted norm<71.044565. Hölder with e2/e4 interpolation yields
 ||A^-1 δμ(eV)||₂ <372.626049.
Thus **independently true total second density ||ν||₂<1204.928913**, vs original2246, no explicit ν polynomial inversion needed. The old equivalent N budget increases to sdγ~9.32005e−5 at same fee; full dynamic R still unpaid. Root fn_tail stronger explicit ν trial *error* bound ~732 uses extra signed correction and is a distinct improvement; here simpler whole ν cap can be used without changing J accounting. With that corrected ν trial, new sdγ N≤.00024 budget permits leftover actual centered tensor remainder norm √9.665(.00024−.000021524727)≈.000679, still no proof. No new integration or Gate D.
