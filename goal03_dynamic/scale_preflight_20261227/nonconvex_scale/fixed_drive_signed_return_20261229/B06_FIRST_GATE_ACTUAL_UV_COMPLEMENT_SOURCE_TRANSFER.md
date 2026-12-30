# First gate: transfer bound for a true UV shell in the full original stationary law
2026-12-30. This gives a quantitative actual full-state alternative to assuming the positive clamped shell field automatically survives elimination. Original fixed-drive zero-field M1, −.234≤τ≤0, shell H contained in |k|/R≥1/2, density n=dim H/V. No new data.

## 1. Full actual complement and clamped reference on the same noise
Let y=P_Hψ, x=ψ−y in the actual full stationary model, m=Eq and z=x−m. The actual y drift is the clamped constant-m shell drift plus the exact complement forcing
$$
 \mathcal D_H(x,y)=-\tfrac1{18}P_H[(x+y)^3-(m+y)^3]
 +aP_H(|Dx|^2+2Dx\cdot Dy).
$$
Couple this actual full trajectory to a stationary clamped active shell u at uniform background m on the same high Brownian noise. There is no assumption of independence of y,x,u. At fixed R a joint stationary coupling exists by time averaging the tight original and clamped invariant marginals. Uniform bounded m follows from original radial moment. From the clamped-shell theorem 5e34b730, E||u||²=O(n), E||u||₄⁴=O(n²).

Let w=y−u, d_H=E||\mathcal D_H||², the actual complement forcing energy. In the actual joint coupling,
$$
 dw=-A_Hw\,ds-P_H[(m+y)^3-(m+u)^3]\,ds/18
 +aP_H(2Du\cdot Dw+|Dw|^2)\,ds+\mathcal D_H ds.
$$
Noise cancels, cubic secant ≥w⁴/4, A_H≥c=2.016. Exactly the quartic Young ledger from 5e34b730 applies: complement forcing costs c||w||²/8+C d_H; active mixed costs c||w||²/8+||w||₄⁴/288+C E||Du||₄⁴; active self term is −a/2 ∫w²D²w, costs c||w||²/2+a²||w||₄⁴/(8c). True clamped bandlimited E||Du||₄⁴≤C n². The strictly positive quartic margin >.00438 proves the actual transfer estimate
$$
 E\|y-u\|^2+E\|y-u\|_4^4\le C(d_H+n^2).
$$
No mixing time or full stationary conditional density equivalence is asserted.

## 2. Bias transfer inequality
The exact contribution of the actual full shell to the uniform physical drift (subtract the drift of field x at the same time) is
$$
 T_H=aEG_y-\tfrac1{18}EC_y
 -\tfrac16 E\int(x^2y+xy^2).
$$
Because z=x−m is orthogonal to y, the cross contribution equals mEA_y+E∫(z² y+z y²). Define B_H=E∫(z² y+z y²) and the clamped source F_H(m)=aEG_u−mEA_u/6−EC_u/18.
Cauchy and the difference estimate give
$$
 |EG_y-EG_u|+|EA_y-EA_u|\le C[\sqrt{n(d_H+n^2)}+d_H+n^2],
 \quad
 |EC_y-EC_u|\le C(d_H+n^2).
$$
The cubic estimate follows by factoring y³−u³ and Cauchy with actual fourth moments E||u||₄⁴=O(n²), E||w||₄⁴=O(d_H+n²). Therefore the exact original full-state source satisfies
$$
 \boxed{|T_H-F_H(m)+B_H/6|\le
 C[\sqrt{n d_H}+d_H+n^{3/2}].}
$$

## 3. Actual cancellation must pay a measurable intershell debt
If m≤6aκ_0²−ε on a shell with |k|/R≥κ_0≥1/2, the clamped theorem gives F_H(m)≥c_ε n for all sufficiently thin shells. In particular at m=0 this holds uniformly in the negative mass window. Thus any sequence of actual full stationary shells for which T_H≤0 must have either d_H/n bounded away from zero along a subsequence, or positive B_H/n bounded away from zero. If d_H=o(n) AND (B_H)_+=o(n), then the positive generated shell field survives in the actual full field. Conversely cancellation cannot be credited to an isolated shell without a definite complement-force or cross-cubic overlap budget.

These are exact actual full-statistics d_H, B_H. The d_H term includes both thermal complement and active difference, not a Gaussian moment surrogate. For a broad complement, P_H x³ and P_H|Dx|² need not vanish. Small shell density alone does not prove either debt small; no such bound is claimed. The full effective critical field also requires all-scale integration and may shift m. This transfer inequality identifies the actual bottleneck rather than presuming independence of high and low modes. First gate OPEN, no new physical acquisitions.
