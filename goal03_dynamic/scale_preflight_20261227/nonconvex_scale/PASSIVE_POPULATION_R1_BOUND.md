# First stationary gradient: deterministic physical population bound and exact orbit-averaged static control

Original R3 passive quartic Gibbs, all physical camera/source settings unchanged. This advances the first Hodge error from point diagnostics to a conservative population **L2 upper**. Not a finite-drive or camera coefficient certificate.

## 1. Auxiliary Gaussian comparison with exact density factor

For g=0 true μ has potential V=1/2⟨X,(I+K)X⟩+∫F⁴/24. Against γ_m=N(0,(m+K)^-1), H=(m−1)||X||²/2−∫F⁴/24, μ/γ_m=e^H/Eγ_m e^H. If m≥1, spatial Jensen ∫F⁴≥||X||⁴ yields H≤3(m−1)²/2. With v=∑1/(m+K), Eγ H=(m−1)v/2−v²/8 exactly. Hence global ratio
    sup μ/γ_m ≤ exp[3(m−1)²/2−(m−1)v/2+v²/8].
For m=1.5, rational exp series outward gives ≤3.34968563062544. This comparison is true passive law, not an active Gaussian approximation. m here is only moment comparison; earlier Hodge construction stays auxiliary mass m_H=3.5.

## 2. Raw coefficients of exact F1

Use notations n=123, qH_i=K_i+3.5, f_ij of F0 from PASSIVE_MATRIX_FREE_HODGE. For retained output −i and ordered inputs a,b,c,d summing to −i,
    W4_i(a,b,c,d)= [∑_(u∈{a,b,c,d}) f_(i,−i−u)] /
                     [24(qH_i+qH_a+qH_b+qH_c+qH_d)],
where an absent intermediate mode yields zero term. This is the top raw rank of W=(-Lγ_H+qH)^−1 R0, since R0=−F0 C and C cubic term is −ΠX³/6. The rank-two raw coefficient is
    W2_i(a,b)= [−(m_H−1)(f_ia+f_ib)/2 + 12∑_p W4_i(a,b,p,−p)] /
                       [qH_i+qH_a+qH_b].
Raw rank0 derivative drops out. For matrix F1_{−i,j}=DW*−DW:
    raw rank3 = 4[W4_j(i,a,b,d)−W4_i(j,a,b,d)];
    raw rank1 = 2[W2_j(i,a)−W2_i(j,a)].
At comparison γ_m, rank3 Wick is raw3, rank1 Wick adds 3∑_p raw3(i,j,a,p,−p)/q_p where q=K+m. All coefficients rational for the selected rational masses. Independent exact Fraction reconstruction of R1=-F1 C on two sparse dyadic-like rational physical Fourier fields matches independent Jacobi implementation within1.39e−17, including uniform output. No reliance on approximate Mehler quadrature values in the population moment computation.

## 3. Gaussian product norm: signed lower ranks, Jensen top rank

Write F1 Wick ranks r=1,3 and C ranks s=1,3. C rank1 coefficient cL=m_H−1−(∑1/q)/2; rank3 c3=−1/6. In any product component with k cross Wick contractions, output −i, left uncontracted A (r−k), right B (s−k), i+ΣA+ΣB=0, coefficient before symmetrization
    D_(r,s,k)(i,A,B)
      =∑_(p1,...,pk) F1_r(i,j,A,p1,...,pk) C_s(j,B,−p1,...,−pk) / ∏ q_p,
    j=ΣB−Σp.
Multiply by k! binom(r,k) binom(s,k), then average over all choices of A from remaining word. For r=s=3,k=1, D depends only on i,A and ΣB=−i−ΣA, as C3 constant: precompute signed sum over p, preserving cancellations. Similarly for other contracted terms. Exact enumeration sums signed symmetrized coefficients for output degrees 0,2,4 (all rank contributions added **before** squaring). For degree6 only r=s=3,k=0; convex Jensen for permutation averaging bounds squared norm by unsymmetrized partition norm. This top bound uses exact B3 momentum histogram of ∏1/q, no assumption of cancellations. Gaussian chaos orthogonality gives sum of squared norms across degrees. For degree d, factor d! times ordered coefficient-squared divided by product q, using multinomial weights for unordered words. Independent generating-function momentum count matches 3,514 ranked degree2 words, 2,302,179 degree4 words, 9,098,616 top partition i,A words. 

## 4. Arithmetic upper allowances and conservative population result

C programs use standard IEEE round-to-nearest long double (verified mantissa64; all q and K exact binary), finite polynomial operations. For arithmetic allowances we use the much worse binary64 unit u≤1.12e−16. f rational division, |f|≤32; error <1e−14. W4 four-factor sum divided by denominator≥420 gives abs error <1e−15. W2 numerator bounded by 2.5*32+12*123*(128/420)<530; 123 additions and previous term errors give error <1e−11 after denominator≥10.5. Therefore raw F3 absolute error <1e−13 (allow1e−12), Wick F1 rank1 error from 123 contractions divided by q≥1.5 <1e−9 (allow1e−8). C rank coefficients are exact constants and 123-term reciprocal sums; their absolute errors <1e−12. D331 sums ≤123 terms; degree4 total coefficient allowance1e−7; degree2 2-contraction at most123² terms times18, coefficient allowance1e−6; degree0 full3 contraction at most123³ times6, allowance1e−4. These allowances dominate direct coefficient and all positive/negative intermediate accumulation errors under uniform absolute bounds, including input arithmetic and products. For top6 use absolute allowance1e−10 on F3*c3. Add error magnitude before squaring. All positive weighted sums inflated by 1+10^-6, which dominates binary64 γ_N for fewer than 10^7 terms and histogram sums of ≤123 per bin at each step. Printed upper ranks are additionally increased by 1e−12 in exact rational final certificate. Float diagnostic density factor is NOT relied on: use 80-term positive rational exp series with geometric tail and rational upper square root. No generic numerical time quadrature or random sample enters the bound.

At comparison m=1.5, Gaussian squared rank masses (top Jensen) ~.01500966,.02309837,.03550848,.04515692. Outward rank sum ≤.11880012; Gaussian RMS ≤.344674; actual passive ||R1||₂ ≤.630828 (conservative). Thus by the exact passive gradient projection identity and spectral gap1,
    ||∇(h−hbar)||_(2,μ) ≤ .631,
    ||h−hbar||_(2,μ) ≤ .631,
for the exact analytic Hodge trial hbar=h0+h1. This is a **population bound under true passive Gibbs**, not an estimate from the earlier RMS .11. It is much looser than the empirical residual, but dramatically improves the initial crude Gaussian product bound (~27.1). It is a deterministic conditional-on-stated-floating-arithmetic certificate for first-gradient error, not yet the camera witness bound. Per-rank Gaussian hypercontractive L4 upper is still ~10.84; unsuitable for precision. Independent Gaussian 384-field diagnostic m1.5 RMS .31554, uniform mean .12415, consistent with norm upper and rank0 constant; not used in proof.

Code passive_hodge_gaussian_norm.c, passive_hodge_R1_gaussian.c, certify_passive_gaussian_norm.py/json, exact sparse raw coefficient audit. All symmetry, histogram and momentum counts independent. Full signed rank6 norm (instead of Jensen) could further tighten but compare to sharply moving actual Gibbs factor; no false exact top-rank claim.

## 5. Exact spatial-orbit average of static witness (fresh actual passive fields)

The original physical passive Gibbs is invariant under the 48 signed permutations of coordinate axes. For each fixed camera observable polynomial p, replace p(x) by 1/48 ∑ p(Rx) for evaluating **expectation** only. Since hbar_c, ellbar_c and all static Hodge and gradient corrections are invariant/equivariant, average the polynomial coefficients under exact permutation of Fourier modes and use unchanged invariant h,k and their gradients. The static expectation of the **same fixed original camera witness** is unchanged. Not a camera augmentation: only its scalar expectation is averaged, no replacement of its variance/denominator or observed KL. Full sign/reversal and movie dynamics unchanged. Independent equivariance check two physical fields max absolute1.16e−19 after rotation. Averaged polynomial sizes ~205k (ψ,ψ1), 8.6k (χ), 522k (ξ).

Fresh independent seed636 n384 physical passive Gibbs starts; frozen previous offset, previous exact static Stein identities and now orbit polynomials (no learned target). Combined static point +8.194e−5 ±1.686e−5 nominal SE, versus 7.682e−5 nominal SE in previous independent non-orbit panel of same size. Additional variance reduction ~20.76× (SE4.56×). Combined with earlier independent dynamic correction +4.172e−5 ±1.674e−5 yields approximately +1.237e−4 ±2.376e−5 nominal SE, about five empirical standard errors from zero. **This is a sign-positive weak-response diagnostic, not a certified sign**: stationary h/ell approximation error, finite numerical movie and error moment upper still needed. Unlike earlier signs unresolved, this is worth targeting proof; do not report as Gate D. Raw static rows and code preserved.

A second comparison reference m=1.75, still same m_H=3.5 physical trial and same μ, gives independent counts, rank masses .01196157,.01369668,.02399449,.03310234 (top Jensen). Exact rational final arithmetic further improves the physical population gradient bound to **0.508** (rounded up), density factor ≤3.116814. This is a legitimate choice between two globally valid auxiliary comparison bounds, not tuning the physical model or gate. 
