# Actual shifted score error: L⁴ and second-density source residual after subtracting explicit physical trial

Original actual R3, shifted physical tangent V=β−42∇∂0U (mathematical zero-mode shift, original physical camera unchanged), as in Agent3 FixedGap gap/score.md and curvature.md. True centered score s, exact explicit trial s_T from tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json, e=s−s_T odd and centered, ||e||₂<2.256. No physical acquisition.

## 1. True score-error fourth norm

For pure J trial shifted by α X0 as proved, actual equation for error gradient uses R'=δμM−δγM+αe0 (sign reversed for physical total shifted score), with exact comparison Gaussian Wick energies: constant (scalar −.1219390922 after shift), rank2 total2.8717477153, rank4 total2.4764843603. True dμ/dγ≤9.665. Fourth-moment ratios of homogeneous Gaussian chaos n satisfy supremum ≤E H_n(Z)^4/(n!)²: product formula for I_n(f)^2, orthogonal chaoses, each symmetrized r-contraction norm ≤||f||² by Cauchy; rank-one tensor attains this bound. For n=2 ratio15, n=4 ratio639 by exact Hermite enumeration. The Hilbert-vector analogue follows by Minkowski on sum of squares (use real components for complex representation). Thus directed exact root upper
    ||R'||_{L⁴(μ)}≤9.665^(1/4) [|constant|+15^(1/4)√Eγ(rank2 norm²)+639^(1/4)√Eγ(rank4 norm²)]
       <20.046.
For actual odd centered e solve A e=±D* R'. Test with e³ (truncate first) and weighted Cauchy gives E e²|∇e|²≤E e²|R'|². True even centered spectral gap≥2 applied to e² yields
    E e⁴≤(E e²)²+2E e²|R'|²≤b⁴+2||e||₄²||R'||₄², b=2.256.
Solve quadratic in ||e||₄² with outward integer roots:
    **||e||₄ < 28.35.**
This is the error of explicit physical score trial, not total physical score. It is applicable because gradient physical source is represented exactly in the trial.

## 2. Second density decomposition and weighted source price

Agent3 shifted ν solves Aν=D*(s V), centered, with pure removable second-order gradient contribution already deleted exactly in full arrow. Define actual (not Gaussian) ν_T=A^-1 D*(s_T V). Then exact difference is
    ν−ν_T=A^-1 D*(e V).
Score error e odd and translation invariant, V_k even charge k. Actual one-form charge coercivity (same as Agent3 gap/score.md):
    ||ν−ν_T||₂² ≤ Σ_k E[e² |V_k|²]/(K_k+2+9||k||_1).
For m≥2 interpolate e between L² and L⁴:
    ||e||_{2m/(m−1)} ≤ b^(1−2/m) U^(2/m), U=28.35,
then Hölder with true weighted V_{2m} norm. The exact rational weighted physical V moment routine from pinned Agent3 3fecffaa gap/score.py is included verbatim as agent3_score_reference.py. It is analytic Gaussian comparison of polynomial source moments with actual density cap, not replacing actual dynamics. check.py reuses exact Hodge residual sum and computes all m=2,...,10. Best m=6 with weighted actual V_{12} norm≤71.0445645 gives
    **||ν−ν_T||₂ <372.627.**
Original total ν cap 2246; this is the unknown-score contribution only after accounting for explicit true ν_T. It is not valid to simply replace 2246 by 372.627 in the earlier error bound without paying ν_T.

## 3. Exact use in signed four-lag Peano test

For original actual curvature filter remainder R=μ r2+μ s(r1+B A^-1 r0), any centered Poisson trials u,v, and Mres=Au−r1−Bv, Nres=r0−Av,
    R=μ(r2+B u)−μ(s Mres)+μ(ν Nres).
Split both:
    R=μ(r2+B u−s_T Mres)+μ(ν_T Nres)
        −μ(e Mres)+μ((ν−ν_T)Nres).
Only the last two pay actual error multipliers 2.256 and 372.627. If one constructs an explicit ν_poly approximant to ν_T with certified norm error C_ν, absorb ν_poly Nres into the signed tested polynomial and pay 372.627+C_ν on Nres. Alternatively solve ν_T Nres by an additional true Poisson dual test and compute its signed part exactly. This is how the bound buys lower residual cost; the known trial pieces cannot be thrown away. The actual explicit ν_T solve and true propagated r_i residuals remain open. No complete A .004 weak noncancellation, no critical Gate D PASS.
