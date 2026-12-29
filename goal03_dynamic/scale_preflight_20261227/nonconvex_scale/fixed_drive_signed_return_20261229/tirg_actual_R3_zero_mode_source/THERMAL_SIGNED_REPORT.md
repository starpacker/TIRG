# Actual original R3 thermal conditional variance and signed active cross compensation

Apply the exact B0 split from integration/B06_THERMAL_ACTIVE_FEEDBACK.md to the original R3 positive fixed-drive stationary comparison already certified. No new physical samples; all inputs are the same true inherited density-radius bound sigma<=.4251917227372341, reference gamma zero engineering mean .824, precisions 9|k|²+2.974, physical psi=X/sqrt3, V=27, a=.18 sqrt3.

Let J=q A/6+C/18, G=∫|Deta|² and actual q-conditional variances. The first two physical terms in the exact B0 split are

T = V E Var(J|q) - a V E Cov(G,J|q)
  = V E Var(J-a G/2|q) - a² V E Var(G|q)/4.

The equality preserves the actual signed active cross term. In particular it upper-bounds the combined contribution by one actual conditional variance, not an unsigned sum. It does not discard the nonnegative subtracted term in a lower-bound claim.

## Exact finite comparison route

Under gamma, q=m_gamma+x is independent of the nonzero Fourier field, v=Var_gamma x. Let y=A-E_gamma A, z=G-E_gamma G. All of y,z are pure Gaussian rank 2, C=∫eta³ is pure rank 3 (no internal pair due exclusion of zero mode), x rank1 independent of y,z,C. Therefore J centered by the q-measurable reference q E_gamma A/6 has rank2 part m_gamma y/6 and rank3 part x y/6+C/18. The latter two are orthogonal by x-centered independence. The actual gamma rank variances are exactly rational:
r2_J=m_gamma² Var A/36,
r3_J=v Var A/36+Var C/324.
For J-aG/2 centered conditionally by q E_gamma A/6-a E_gamma G/2, the rank2 part becomes m_gamma y/6-a z/2, so
r2_P=r2_J+a² Var G/4-(a m_gamma/6) Cov_gamma(A,G).
Rank3 is unchanged. The exact mixed moment Cov_gamma(A,G)=2 sum nonzero (|k|²/R²)v_k² is positive.

Gaussian hypercontractivity with the exact degree-wise Ornstein-Uhlenbeck chaos scaling gives for a centered polynomial F=F_2+F_3
||F||_4² <= 9 ||F_2||_2² +27 ||F_3||_2²;
this follows by applying the Gaussian hypercontractive semigroup at factor 1/sqrt3 to 3F_2+3^(3/2)F_3. Thus
mu F² <= r2+r3 +sigma sqrt[(9r2+27r3)²-(r2+r3)²]
by the inherited actual density-radius Cauchy bound, all outward rational. Conditional variance under *true* mu is less than the squared difference from any function of q, so the above comparator-centering trials bound the actual conditional variances without treating actual q and eta as independent.

## Results
- Actual V E Var(J|q) <= 0.080884816842877576.
- **Combined actual thermal−active cross term T∈[-0.011259837379029833,0.069109287948522848].**
- Using actual finite R3 Lambda lower .302987455767889579, this combined term can cancel at most 22.81% of that lower recovery scale (same finite conditional certificate). The separate actual score response -V Cov(F,R_q|q) and marginal shape term still enter B0; the combined term is NOT B0 itself.

Exact lattice sums plus rational square-root enclosure in thermal_signed_check.mjs and THERMAL_SIGNED_RESULT.json. Original R3 prior actual total B0 upper .0653093 was computed independently from true variance, not by substituting this term. These are useful finite separate physical feedback components and preserve the right sign, but cannot be extrapolated to the genuine negative-mass critical family, where stationary conditional variances and current-driven relative score response must be proved independently. Gate D OPEN.
