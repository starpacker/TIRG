# True R3 passive charge Gram M-matrix yields strict signed Ritz pair at h=.004

Original true interacting passive R3, r=u=1, same closure endpoints f=X_a X_c,g=X_b² and charge 2b basis. This uses collaborator's all 253 actual offdiagonal Gram interval certificates (not assumed phase signs), and root refined actual power intervals. It is a strictly signed **true Ritz semigroup entry**, not yet the complete original physical semigroup entry or the weak pure-J² arrow.

Let G actual 23×23 quadratic Gram, D exact diagonal Dirichlet Gram with individual power intervals. All 253 distinct G offdiagonals strictly negative and diagonal positive. Exact componentwise interval lower/upper matrices L,U from the source certificate, L≤G≤U entrywise. Rational Gershgorin row margin for L is ≥.0001668043393913 >0, so L is a nonsingular M-matrix; G and U are Z-matrices with L≤G≤U and positive diagonal, hence nonsingular M-matrices too. Their inverses are entrywise positive. Exact identity A^-1−B^-1=A^-1(B−A)B^-1 for M-matrices gives interval U^-1≤G^-1≤L^-1 entrywise. Compute exact rational inverses of L,U; no numerical roundoff. D from actual P_p+P_k or repeated pair 4P_p; use outward refined Schur power bounds.

The true Ritz covariance matrix at h is S_h=G exp(−h G^-1 D). Write C=G^-1D≥0 entrywise, with componentwise C_lo=U^-1 D_lo,C_hi=L^-1 D_hi. Then
  **S_h=G−h D+Σ_{n≥2} (−h)^n D C^(n−1)/n!.**
For offdiagonal entries D term zero. Each D C^(n−1) is entrywise nonnegative, bounded componentwise by corresponding lower/upper matrix products. Alternate these intervals with exact rational coefficients. Tail n≥13 bounded in row-infinity norm using h||C_hi||∞≤.634247707807; for entry ij tail ≤D_hi,ii h^13 ||C_hi||∞^12 /[13!(1−h||C_hi||∞/14)].

At original h=1/250=.004 and f,g indices 17,22 of agent's actual 23 basis, exact script (verify.py with actual dependencies) gives:
  G_fg∈[−6.7071557583e−6,−7.203359031e−7],
  series tail ≤3.065e−16,
  **−6.718e−6 < (S_h)_fg < −5.69e−7**.
Directed exact guards, display tighter −6.717141706584747e−6/−5.694902066694681e−7. This is an actual signed improvement over Loewner-only Gram (both signs allowed) and does not use Gaussian reference matrix entries in the exponent.

However the true full physical projected semigroup includes Q off-basis propagation. Prior actual two-sided raw Ritz residual cap <1.976e−5 is larger than this signed margin. The above strict sign cannot be extended to full physical pair unless the element-specific signed residual is controlled; exact Bochner M−D G^-1 D static degree-four ledger is the next step. Neither raw passive pair sign nor the static Gram sign alone establishes actual weak a² direction sign, which additionally requires the true T1,T2,D1 and stationary score endpoint sources. No physical acquisitions, confirmation or Phase04. Gate D remains open.

## Subsequent strict full passive raw pair sign (supersedes the Ritz-only limitation above)

Use actual Bochner M interval matrix (all 253 non-diagonal strictly positive) from collaborator. Residual Gram R†R=M−D G^-1D, target ij interval [−.01009558774904,+.01016381878097], diagonal upper Ri_i≤.711361, Rj_j≤.770234. Here residual columns R=(I−Π)A F. Two-sided Duhamel gives exact full covariance difference
  S_true(h)_{ij}−S_Ritz(h)_{ij}
    =∫_{s,r≥0,s+r≤h} 〈R e^−sC e_i, P_{h−s−r} R e^−rC e_j〉 ds dr,
with actual full passive P (not compressed Q propagation). Because all these functions retain original charge2b and even parity, A≥38 on this sector. True C=G^-1D has nonnegative entries, and each diagonal C_ii≥D_ii/G_ii≥38 by charge Rayleigh and SPD inverse. Offdiag E=C−diag C has actual nonnegative upper E_hi. Exact row norm h||E_hi||∞≤.010503. Via diagonal Duhamel majorant,
  |e^−sC e_i−e^−s C_ii e_i|≤e^−38s (e^{s E_hi}−I)e_i componentwise.
Using exact upper residual diagonal square roots and positive exponential series to account for other basis modes, write e^-38s times mixing caps Δr_i,Δr_j. The integrated two-arm mixing fee is bounded by
  e^−38h h²/2 (Δr_i sqrt Rjj+Δr_j sqrt Rii+Δr_i Δr_j) ≤1.228035e−7.
This scalar exponential factor used a directed upper from its positive inverse Taylor. Remaining unmixed direct term has exact leading signed residual fee ≤6.984481e−8 (using R_fg upper). For τ=h−s−r,
  〈R_i,P_τ R_j〉=e^−38τ[〈R_i,R_j〉−∫₀^τ 〈R_i,(A−38)e^−v(A−38)R_j〉dv].
Since A−38≥0, inner integral absolute bound by energy Cauchy ≤||∇R_i|| ||∇R_j||. This is a physical full generator bound, not a guessed derivative sign.

Crucial actual directional residual improvement (agent fn_history true R3 actual Krylov ledger): the Gaussian-anchor polynomial Rγ,i=(L_μ+λγ,i)F_i has exact comparison L² and gradient bounds even though the underlying μ is the true interacting passive. Actual R_i=−(1−Π)Rγ,i. Using genuine true density comparison dμ/dγ≤9.664731, and true Ritz maximal eigenvalue ≤||G^-1D||∞≤158.562,
  ||∇R_i||_μ ≤ √9.664731 (||∇Rγ,i||_γ+√158.562 ||Rγ,i||_γ).
This follows by gradient triangle, true orthogonal Π contraction and true Ritz energy upper on its range. The actual directed Gaussian source norms (not Gaussian propagation assumption) are .07064950 and .70542367 for F, .10314582 and .98601593 for G. Directed easy square-root caps 3.109 and 12.593 give actual gradient product ≤35.229460. Integrated cross kernel error ≤e^-38h h³/6 times this product.

Combining exact rational bounds in updated verify.py:
  Ritz upper −5.6949020667e−7,
  mix ≤1.228035e−7, leading R cross ≤6.984481e−8, shifted cross-time ≤e^-38h h³/6 times35.229460,
  **S_true(h)_fg ≤−5.4050549436×10^-8 < 0** (display; exact guard <0).
The sufficient cross kernel magnitude threshold was41.128538, safely above actual35.229460. Thus this is now a strict **full original true passive raw pair covariance sign at h=.004**, with all off-basis propagation included. It is not just a Ritz sign. Source-only code includes actual M interval and comparison residual dependency and exact directed guard. No claim about actual weak J² direction sign: raw passive correlation is symmetric under time reversal; actual score/current insertions remain a different signed computation. No change to gate or physical protocol.
