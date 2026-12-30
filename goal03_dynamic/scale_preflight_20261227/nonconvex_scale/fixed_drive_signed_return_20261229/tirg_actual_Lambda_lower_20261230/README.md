# First gate: direct unconditional restoring Lambda lower, original full active law
2026-12-30. This is not an effective gap theorem. It gives the actual *instantaneous diagonal restoring* Λ=τ+E∫ψ²/6 a strict uniform lower, **without** assumptions on q variance, skew, standardized moment, Gaussianity, or reflection symmetry. Original zero external field, a=.18√3, continuous M1 whole Fourier sphere:

| τ lower boundary | sufficiently-large R, true Λ lower |
|---|---|
| −.234 | .093 |
| −.20 | .120 |
| −.175 | .140 |
| −.15625 | .157 |
| −.30 | .020 |

At R4 the exact geometry yields .080,.110,.130,.145 for the first four windows. At R5 endpoints .090,.145; R6 .090,.155. Finite R statements require no physical integration. Unlike the earlier small-S lower on ell (R7 integration), this is a direct bound on Λ itself, no critical shape hypothesis. The new lower sharpens the required conditional-force threshold 5dd664e3 but cannot certify its missing upper.

## Actual stationary projection
Use the actual signed worker projection (a27605f, round5/r4/moments/SIGNED_ZH.md), not a Gaussian surrogate. For the full invariant density negative score f_i=−∂_i logρ, let U=Σ nonzero e_i f_i/I_i, J=E∫ U², g*=E∫|DU|². Denote m=Eq, z=E∫ψ², Y=E∫(ψ²−z)². IBP gives E∫(ψ−m)U=J and E∫(ψ²−z)U=2mJ. In particular w=ψ−m−U has true E∫w²=z−m²−J, and is orthogonal to U. The zero-mode stationary drift gives exactly
```
18a EG = 18τ m + E∫ψ³
       = m(z+2J+18τ) + E∫(ψ²-z-2mU)w .
```
Consequently with d=z−m²−J≥0,
```
18a EG ≤ m(z+2J+18τ)+sqrt(d*(Y−4m²J)).
```
The actual radial score bound from the same pinned source is
```
(1−a²/8)Y ≤18 n+18t z−z²−(162−18am)g*
```
where τ∈[−t,0], n=N/V. This comes from actual radial balance, score projection of gradient power and Young, no decoupling.

## Direct contradiction on Lambda
Assume Λ=τ+z/6≤D, then z≤6(t+D). For m≥0,
```
m(z+2J+18τ) ≤ m(18D−2m²−2d).
```
For m<0, with u=|m|,
```
m(z+2J+18τ) ≤ u(18t−u²−3J−d).
```
These are sharper than inference through ell without controlling q shape. For a rectangle z∈[zlo,zhi], |m|∈[lo,hi], iterate actual directional score bounds for J,g* with cap Λ≤D and upper Y from the radial inequality; round Y upward to nearest eighth for cache. Bound Y using maximum of concave 18n+18t z−z² on the feasible interval [max(zlo,J_lower+lo²),zhi]. The square-root residual is maximized explicitly over 0≤d≤zhi−lo²−J_lower, retaining the favorable linear −2lo*d or −lo*d. Score integration for large R uses exact geometric-cell Riemann bound from signed.py; finite R uses exact lattice counts. The improved actual EG upper (.526 or .553) and lower (.353 or .3429) from 018c2e0 are used only in the eventual large-R certificate; no explicit first R for these bounds is claimed. Finite R uses only exact radial upper and actual score projection. Every rectangle with nonpositive certified gap is recursively split until excluded; any surviving box fails. Exact positive endpoint checks: 118 nodes at t=.234/D=.093, min certified gap >.000057; 204 at t=.15625/D=.157, min >.000785; 246 at t=.30/D=.02, min >.000456. All output exact rational. No stochastic computation. Reproduce python joint_lambda.py > RESULT.json.

## What this decides
At genuine conventional criticality with u_fisher→0, the exact scalar condition from 5dd664 requires D_force=V E Var(b_q|q)≥Λ²/K. Now Λ cannot vanish by bare/diagonal softening anywhere in these windows even with unusual q shape. True nonzero mode feedback must create the whole cancellation. The actual upper on D_force or B0/ell remains unproved uniformly; keep original first gate INCONCLUSIVE unless separately closed.
