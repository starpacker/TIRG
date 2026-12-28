# 真 B 五帧 conditional drive–time covariance：最优有号证书与归档审计

Mathematics-only, original actual M1 R3, h=.004, original noisy B movie, four-law mixture M; no new physical samples/confirmation. Labels σ=drive sign, τ=direction. a=Eσ|Y (sign odd/time even), b=Eτ|Y (sign even/time odd), c=Eστ|Y (both odd), k=c−ab. Target actual conditional information increment (not weak p_R)

    R_ct=E_M[k²/(1−a²)];
    H_fixed−H_mixed=R_ct, KL_fixed−KL_mixed≥2 R_ct.

Strict Gaussian detector yields |a|<1 a.e.; otherwise null-known label convention. Previous scalar/moment archive bounds not sufficient to prove R_ct>0 (independent exact abstract countermodel in prior audit).

## 1. Exact variational dual, respecting the two symmetries

Since k=E[(σ−a)(τ−b)|Y]=E[(σ−a)τ|Y], weighted L² duality gives

    R_ct = sup_{O bounded} {2 E[(σ−a)τ O]−E[(1−a²)O²]}
         = sup_{O bounded} (E[k O])²/E[(1−a²)O²].

Positive part can be used for a signed witness. Optimal O=k/(1−a²) or bounded truncations; choose time-odd and sign-odd O by symmetrizing (numerator retained, denominator not increase). This is exact for any finite R; not using absolute product of label norm bounds.

Any test depending on only **two** of B's three complete mode histories gives zero numerator: combine drive field inversion with a translation that restores the two selected charges (linearly independent) while flipping omitted third by d=a+b relation. Actual M equivariant, original independent circular detector transforms accordingly. This involution leaves selected histories fixed, flips a and c, preserves b, hence k odd and E[k|any two-mode S]=0. This includes shared ab and rotated bd, and ac. Power-only movie sign-even also blind. Thus lower conditional covariance test must genuinely use all three raw B mode histories, e.g. triadic time-odd witness, not a common-pair-only power test. This selection says nothing about magnitude for allowed three-mode tests.

## 2. Controlled surrogate certificate using single original positive-forward law

Suppose independently certified bounded approximation A(Y)≈a with ε_a≥E(a−A)^2, A sign-odd time-even. For O odd/odd,

    E[kO]=E_{++}[(1−A)O]−E[(a−A)bO].

Derive via four-law symmetry E[cO]=E_{++}O, E[AbO]=E_{++}AO. Error ≤sqrt(ε_a) sqrt(E[b² O²]) ≤sqrt(ε_a H_fixed)||O||∞. Denominator upper: E[(1−a²)O²]≤E[(σ−A)²O²]=E_{++}[(1−A)²O²]. The last equality sign/time parities. Thus even without evaluating exact a, rigorous lower certificate from signed joint polynomial/smooth tests plus posterior approximation error.

Better **orthogonalized two surrogate** version: take B(Y)≈b, sign-even/time-odd; ε_b≥E(b−B)^2. Then exact

    E[(σ−A)(τ−B)O]=E[k O]+E[(a−A)(b−B)O]
                   =E_{++}[(1−A)(1−B)O].

Only product approximation errors appear, so

    R_ct ≥ ([E_{++}(1−A)(1−B)O]−||O||∞ sqrt(ε_a ε_b))_+²
                  / E_{++}[(1−A)² O²].

If desired optimize finite O basis with protected numerator vector and denominator Gram; robust signed support over error ball (do not optimize on confirmation). Here A,B are purely posterior approximants, not redefining physical p or j. Their errors can be certified from squared posterior norm upper + witness moments: ε_a=H_a+E A²−2E_{++}A (for A appropriate parity); ε_b similar. Existing H_a and H_fixed give only loose errors, and joint composite expectation above hasn't been certified in archive. This specifies one concrete low-dimensional signed mathematical target, no need direct path-density inversion if joint test moments can be protected.

## 3. Exact four-cell density certificate with Simpson correction

Let C range over finite raw noisy B movie cells, partition equivariant under time reversal and third sign flip (include transformed orbit). m_C=M(C), label probabilities pστ(C)=P_M(σ,τ,Y∈C); conditional table P_C=p(C)/m_C. All four cell probabilities follow from **same actual original P++** over the four transformed cells (times prior 1/4); no sign-reversed trajectory acquisition needed. Conditional a_C,b_C,c_C computed from table, determinant gives

    k_C=c_C−a_C b_C=4 det(P_C).

But conditioning coarser can create spurious conditional dependence (Simpson):

    k_C=E[k|C]+Cov(a,b|C).

Thus even strictly positive cell determinant is NOT automatically lower bound on raw movie R_ct. Let Δ_a=E(a−a_C)^2, Δ_b=E(b−b_C)^2, actual Gram losses under binning. For any bin-constant O,

    |E[O Cov(a,b|C)]|≤||O||∞ sqrt(Δ_a Δ_b),
    E[(1−a²)O²]≤E[(1−a_C²)O²].

Hence with η=√(Δ_aΔ_b):

    R_ct ≥ sup_{O bin}{ 2 E[k_C O]−2η||O||∞−E[(1−a_C²)O²] }.

Also ratio form ([E k_C O]−η||O||∞)_+²/E[(1−a_C²)O²]. This is robust optimal dual for given uniform Simpson error; proof immediate by exact variational formula above. To implement, introduce cap L≥0, maximize per cell concave quadratic with O_C=clip(k_C/(1−a_C²),−L,L); optimize 1D capped objective −2η L. Certified cell intervals can be propagated with any fixed rational O, no need exact optimum. This pays coarsening dependence rather than mistaking it for actual raw conditional covariance.

Existing Gaussian detector binning theorem for bounded labels applies to a,b on raw noisy linear coordinates (detector independent of labels/latent); it can upper bound Δ_a,Δ_b from grid step, e.g. universal k=1 error O(d step²), or adaptive H-dependent bound if H known. Nonlinear powers already lose sign. Thus if one could certify actual four transformed cell probabilities using existing density/semigroup analysis, this is a mathematically valid route without new physical acquisition. It does not assert preexisting cells are sufficient.

## 4. Archive inspection: exact missing objects

Inspected actual files `recovery_archives/collab/TIRG_Phase03_mixing/base/density_history_filter/joint.json` and `r3/raw/joint.json`: top keys A,B, subkeys plus,minus,positive,negative,history,norm4sq — these are actual joint drift/energy moment bounds, not cell probabilities or posterior functions. `base/density_tri_visible/joint.json`: P,J2,P_minus_J2,JF,projected_U_lower/upper are latent projected moment/variance entries. `base/density_hist_scale/movie.json`: matrix,candidates,movie,A_signal,B_signal are conditional prediction/history budgets. `r3/raw/moments.json`: ± direction, a/c/d drift moments. `phase_shared/.../signed_support_grid.py` is rational parameter/support grid for density source bounds, not observation-space four-label cells. `rg/binning.md` is theoretical detector binning theorem, not an actual evaluated grid. No archived joint raw observation-cell probabilities, no independently protected E ab O or E_{++} A B O for a,b posterior approximants, and no full B sign-mixed time posterior H_b upper below fixed-drive lower. Old `upstream/gauss.md`/`movie.md` define conditional product u_B v_B and residual w_B−u_Bv_B (opposite ANOVA), but are definitions/theoretical controls or synthetic counterexamples; not actual protected c−ab conditional covariance numerical bound. Old fixed-drive third-mode KL lower cannot substitute mixed-over-sign conditional KL.

Actual protected B c-label witness O_B yields E cO≥1.1508098131e−5, E O²≤5.14672610694e−6, E O⁴≤3.583946066121e−9; p_label² upper .01213802834, H_b≤H_fixed≤6.51243470e−5. Existing generic Hölder fee for E ab O is ~2.07e−5, exceeds signal (previous audit). Thus even known signed triadic direction not enough unless approximate posterior residual/joint product protected. Stronger old finite-drive signed latent projection 73.81% concerns different A test, cannot price this product.

The newly derived joint density/orthogonalized witness certificate identifies precisely what can be added by mathematical work on existing actual law. It does not warrant additional physical integration. No Gate D or critical inference.
