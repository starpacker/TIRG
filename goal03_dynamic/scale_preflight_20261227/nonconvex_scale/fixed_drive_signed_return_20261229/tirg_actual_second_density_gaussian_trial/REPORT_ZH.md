# Explicit actual second-density trial: Gaussian correction of degree four, exact source residual

Original R3 physical shifted weak source V=β−42 grad∂0U; true score s, explicit shifted score trial s_T from tirg_actual_score_weighted_residual, actual error e=s−s_T. Actual second density coefficient ν=A^-1 D* (s V) (pure independently reversible second-order drift removed as in Agent3 signed Peano proof). Define ν_T=A^-1 D*(s_T V). This note constructs an explicit polynomial approximation with strict true error, no new physical acquisitions.

Let M be linear Gaussian Hodge primitive of true physical pure J curl. Jγ=−δγ M, Gaussian solenoidal, sign chosen for total physical +β. Since s_T includes −α X0,
    V−grad s_T=Jγ+α e0.
Thus
    s_T V=grad(s_T²/2)+s_T(Jγ+αe0).
Gaussian divergence of second term is
    δγ(s_T(Jγ+αe0))
       =−Jγ·grad s_T + α(a0 X0 s_T−∂0 s_T).
This is degree at most FOUR rather than nominal degree six, because exact Gaussian solenoidal current cancels highest derivative term. Define exact Wick-space Gaussian Poisson correction
    η=Aγ^-1 δγ[s_T(Jγ+αe0)],
by dividing each nonconstant neutral Wick coefficient by sum of involved Gaussian precisions. The constant source vanishes exactly. Then explicit actual trial
    ν_hat=(s_T²/2+η)−E_μ(s_T²/2+η)
has actual error equation
    A_μ(ν_T−ν_hat)=δμ R,
    R=s_T(Jγ+αe0)−grad η.
R is Gaussian-solenoidal, but not automatically actual-solenoidal.

Actual Bessel/one-form charge estimate for physical output p (odd coefficient parity):
    ||ν_T−ν_hat||²≤Σ_p E_μ|R_p|²/(K_p+2+9||p||_1).
Using actual density cap9.665 and exact Gaussian Wick product for R (rank1/3/5): script check.py enumerates 10 cubic output orbits and all cross contractions, constructs η by orbit-summed neutral source then full reconstruction. Directed exact result
    **||ν_T−ν_hat||₂ <386.518.**
The physical score-error source identity from tirg_actual_score_weighted_second_density (root) gives <372.627, independently refined by agent to <352.011. Hence with THIS explicit trial, actual ν error <738.529 under refined bound (or <759.145 using original error cap). This is much smaller than previous total ν cap2246, but ν_hat must be INCLUDED in the signed Peano likelihood coefficient, never simply dropped.

The companion agent's Hodge product identity yields another explicit trial with smaller residual by eliminating much of degree-five Gaussian-solenoidal source in true μ. Retain both certificates: direct trial above is independent algebraic cross-check; use best actual bound with its own appropriate polynomial. Full true dynamic residual r0/r1/r2 and signed Peano center remain unpaid.

For practical handoff, LEDGER.json.gz is the exact gzip of generated full polynomial ledger, including 25,519 η Wick monomials. SUMMARY.json has exact residual bounds, full ledger hash, row prices and coefficient count. Reproduce with python check.py > LEDGER.json and verify hash; ν_hat is represented factored as half s_T² plus η rather than materializing degree6 product. Centering value irrelevant when paired with actual centered N. No data or protocol changes, no actual frozen h PASS or critical Gate D.
