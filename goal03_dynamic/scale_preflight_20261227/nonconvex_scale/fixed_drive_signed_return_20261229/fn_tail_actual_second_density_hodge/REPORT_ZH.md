# Actual shifted R3 second stationary density: Hodge reduction to a cubic contraction and explicit quartic Gaussian Poisson trial

Original actual passive R3 r=u=1, K=9|k|², analytic comparator γ mass 5/2, original physical weak shift X=Y+42g e0 as in Agent3 (mathematical translation, not a physical parameter change). True centered first stationary score s=s_T+e uses exact shifted cubic/linear s_T in tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json with actual ||e||₂<2.256. Second stationary coefficient ν=Aμ^-1δμ(s V) centered; V actual physical shifted tangent. This is a true finite-R response approximation, not a proof of full A movie arrow, nonzero fixed-drive or scale limit. No new samples or git.

## 1. Exact lower-degree source decomposition

Let M be the existing closed linear pure-J Gaussian 2form, jγ=δγM, R=δμM−δγM. With α the certified shift of J trial, physical shifted V=∇s_T−jγ+αe0. The weighted codifferential product rule on 2forms is
    δμ(s_T M)=s_TδμM−(ds_T)⌟M.
Define C=(ds_T)⌟M, explicitly in physical output p:
    C_p=Σ_k c(k,−p) X_{p−k} ∂_{X_-k}s_T,
only degree3+linear. Exact vector identity
    s_T V=∇(s_T²/2)−δμ(s_T M)−C+s_T(R+αe0).
Since δμ²=0, the entire known high-degree solenoidal term drops from the second-density Poisson source (no approximate projection or Gaussian assumption). Hence
    ν = centered_μ(s_T²/2) − Aμ^-1δμ C
          + Aμ^-1δμ[s_T(R+αe0)] + Aμ^-1δμ(eV).
This differs from simply taking Gaussian ν_T source: it retains the true interacting primitive correction as Rshift, and prices C of degree3 rather than s_T jγ of degree5. Correct α sign: physical V−∇s_T=−jγ+αe0. All potentials/solutions convention δμ is gradient adjoint, Aμ=−Lμ.

## 2. Actual Gaussian polynomial correction to cubic C

Let η_C=−Aγ^-1δγ C (γ centered). In Wick basis δγ C adds a_p X_-p in normal order; derivative contraction exactly cancels, a_p=1/s_p. Divide each resulting neutral scalar monomial (rank2 or4) coefficient by Σ a_roots, with minus sign. Scalar coefficient list computed exactly, including all cutoffs, 25,518 nonzero neutral Wick monomials in ETA_C.json. Its gradient computed by Wick derivatives and used directly to form C+∇η_C BEFORE squared norm. For actual scalar Poisson of vector B of odd coefficient parity,
    ||Aμ^-1δμ B||² ≤〈B,A1μ^-1 B〉 ≤ Σ_p ||B_p||²_μ/[K_p+2+9||p||₁],
using gradient/Witten intertwining and actual charge odd gap. Transfer once via true μ/γ≤9.665. Exact Gaussian row Wick evaluation gives
    ||Aμ^-1δμ C||₂ <150.575007,
    **||Aμ^-1δμ(C+∇η_C)||₂ <46.685377**.
Thus use ν_hat=centered_μ(.5s_T²+η_C), NOT ignoring trial grounding or μ-centering. This correction is an explicit deterministic polynomial evaluated on true μ, not an actual Gaussian stationary coefficient claim.

## 3. Weighted product with direct residual, exploiting output chaos orthogonality

Exact s_T Gaussian chaos energies rank1=.472673793707, rank3=75.386678371055. Rshift rank0 only zero output, value −.121939092219, ranks2/4 from exact direct residual ledger. First bound via Gaussian kurtosis 3,93 for s_T, and 15,639 for R rank2/4 gives actual ||s_T||₄<49.137 and weighted Rshift L4 norm<6.363205; product <312.665. This does not presume independence.

Stronger bound from Wick contraction product formula: for homogeneous f_n=I_n(F), g_m=I_m(G), rank ℓ=n+m−2r product term is r! binom(n,r)binom(m,r) I_ℓ(sym(F⊗_r G)). Its L² norm ≤
    r! binom(n,r)binom(m,r) sqrt(ℓ!/(n!m!)) ||f_n||₂ ||g_m||₂
by tensor contraction Cauchy. For complex Fourier coefficients use complexification of the real Gaussian Hilbert space; conjugation in norm and real contraction preserve Cauchy. Sum only within each output rank ℓ, then orthogonal squares, not a triangle over all degrees. Apply to s_T ranks1,3 and each Rshift_p ranks0,2,4, transfer once by density bound, then sum over exact output cubic orbits with actual odd-charge denominator. Exact rational square-root upper arithmetic in check.py gives **||Aμ^-1δμ[s_T(R+αe0)]||₂ <270.126** (much smaller than global residual×score norm).

Combining two known-trial residual components yields ν_T−ν_hat <316.812. Independent actual remainder eV from tirg_actual_score_weighted_second_density is <372.627. Therefore **||ν−ν_hat||₂ <689.439**, whereas earlier total ν bound was 2246. This is an error to an explicit centered degree-six+quartic trial, not a total ν norm; the polynomial trial MUST be included in any subsequent signed Peano curvature expectation. The true second-density remainder is still not guaranteed small enough to certify original h=.004 A arrow.

Reproduce `python -B check.py` (exact weighted contraction/product bound) and `python -B project.py` (ETA_C.json). The latter includes all rational Wick coefficients; no new physical simulation or numerical path fit. No critical extrapolation, no confirmation, Gate D open.
