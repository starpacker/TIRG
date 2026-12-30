# B06/B10 — extend explicit contracted shell analysis to interior radii
2026-12-30. Original fixed physical drive a=.18√3, mass window τ≥−.234. This is an enlargement of the **individual shell** mathematical contraction scope, not a simultaneous contraction of their union. It supports using B02 conditional path concentration in interior contracted bands, not only the sharp boundary.

## Rescaling must retain the original full field bandwidth
Take κ∈[1/4,1], a real test v supported in [(1−δ)κR,κR], δ≤1/2000, κR≥1. Put D'=D_sp/κ (effective radius κR). The scalar near-eigenshell multiplier proof in [B10 explicit scope](fn_field_B10_explicit_shell_scope/REPORT_ZH.md), §§1–4, uses only the v-support for its log sublevel, Hessian and d=Δ'v+v bounds. They remain exactly valid with radius κR. Crucially the background ψ remains in the original full R sphere, including all outer modes. Thus F=ψv has D'-bandwidth ≤1+κ⁻¹=:M, **not 2**. Pay this factor rather than rescaling the background or claiming a narrower physical cutoff.

For completeness, the B10 first divergence identity has the upper estimate |I'|/||F||≤M ||B q'||₂+||q'C+ιe+(1+B+ι/3)d||₂ from triangle/Cauchy, I'=∫ψ(v Δ'v+|D'v|²), q'=|D'v|. The original scalar signed proof bounds the same two nonnegative norm fees with M=2 by C_δ=3.66+327δ+.0002 (its two Young inequalities and integrated signed square terms, plus explicit d remainder). Since M≥2, bound the second norm by its M/2 multiple too. There is no change of its internal signed C/G scalar certificate. All other v-only derivative and scalar geometries are unchanged. Hence its rescaled valid upper is
 **|I'| ≤(1+κ⁻¹) C_δ ||ψ v|| ||v||/2.**
This is deliberately conservative. Restoring physical scaling, I=κ² I'; active derivative term in original Jacobian is −a I (by integration by parts). This is why the loss scales as κ²(1+κ)² rather than κ⁴ for a full-band background. The latter, more favorable scaling would erroneously assume a changed field cutoff.

Spend only 99% of the quartic damping 1/6, as in B10, preserving the remaining 1% at actual ψv. The kinetic contribution is ≥9κ²(1−δ)². Thus
 ⟨v,b'(ψ)v⟩ ≤−m(κ) ||v||²−(1/600)||ψv||²,
 m(κ)=9κ²(1−δ)²−.234−(.5832/.99) C_δ² κ²(1+κ)²/4.
All constants in this line are physical s units.

## Exact uniform interval
At δ=1/2000, Cδ=3.8237. With A=9(1−δ)², B=(.5832/.99) Cδ²/4, m(κ)=κ²[A−B(1+κ)²]−.234. Its derivative is 2κ[A−B(1+κ)(1+2κ)], whose bracket strictly decreases in κ; any interior turning point is a maximum. Therefore min on [1/4,1] occurs at an endpoint. Direct rational evaluation gives m(1/4)>.11766 and m(1)>.14409. Since the lower width makes kinetic larger and loss smaller, the same holds if δ≤1/2000. Consequently
 **⟨v,b'(ψ)v⟩ ≤−.11||v||²−(1/600)||ψv||²**
 for every full original background ψ and each such individual shell, uniformly at τ≥−.234. Exact check of endpoint >11/100 is a rational inequality, not a fitted critical scale.

This individual-shell scope spans radii κ≥.25, i.e. 98.4375% of the continuum ball volume, with permitted relative width twelve times the older 1/25000 near-edge certificate. It does NOT mean that the direct sum of those shells is uniformly contractive; off-diagonal coupling between them is not controlled.

## Actual conditional B02 reuse boundary and direct response
For an individual interior shell of fixed integer width w, at sufficiently large R it meets its relative width condition. The B02 conditional path proof is based on shell contraction with full complement path retained, rank O(R²w), thin-shell L4/convolution geometry and original full-field drift/moment assumptions. With κ≥1/4 fixed, those geometric constants remain uniform after scaling the radius κR: all original full-field derivatives and ambient dimension are still bounded at R. No independent cutoff or new noise is involved. Thus the same conditional concentration argument can be used on these interior individual thin shells, not only at the sharp physical boundary; growth-width generalization must still check the specific thin-shell constants. The time-dependent tangent memory estimate in B06_ACTUAL_TANGENT_SHELL_RETURN_TRUNCATION.md also applies to each such interior shell. A deterministic average across disjoint eligible shells selects ones with small true row/column source budgets, but adding returns as independent would be invalid.

## Debt
The widest unresolved low band now contains κ<.25, plus **joint** interactions between all individually contracted shells. Conditional concentration of one shell and small direct return in one shell do not pay the old low-history response or full source P(H_m). This is a conservative analytic scope extension, not uniform criticality exclusion, not original h sign, and not Gate D PASS. No acquisitions.
