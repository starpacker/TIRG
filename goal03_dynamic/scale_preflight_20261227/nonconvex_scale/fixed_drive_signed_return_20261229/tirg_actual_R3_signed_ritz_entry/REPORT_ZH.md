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
