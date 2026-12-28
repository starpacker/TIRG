# Actual signed quadratic wedge: two-kernel identity and negative/positive diagnostic

Fix the original triad and c; use the same reference damping and the frozen ordinary K/J definition. Write e_a=Ka−d_a a, e_b=Kb−d_b b, E_j=K^j a−d_a^j a, F_j similarly. Exactly E_1=e_a, E_2=K e_a+d_a e_a. Only (j,l)=(1,2),(2,1) contribute to the quadratic term in the four-step expansion, so
  Q=Σ_i c_i Re[(d_a+d_b)<e_a,J e_b>+<K e_a,J e_b>+<e_a,J K e_b>].
For antisymmetric accepted-edge score T=t_f−t_r, J's bilinear formula is
  <u,Jv>=1/2 E_{μq}[α T (conj(u_x)v_y−conj(u_y)v_x)].
For each endpoint, an estimator of e is the actual conditional OU-inverse formula (previous exact low-degree derivative); an independent proposal and independently drawn residual at its proposal/hold branches estimate K e. Within any opposite-endpoint product, all conditional proposal coordinates are independent. Across terms/arms we share data only linearly (common random numbers), not by assuming a product of correlated conditional estimates is unbiased. All 48 spatial symmetries act jointly on every factor; 24 distinct planar camera orientations each occur twice. Scalar edge scores/gates invariant under rotations and sign permutations are factored outside the orbit average. This is an exact nested-integral identity even with nonlinear model and true gate.

Existing fixed mathematical roots 8751/8752, 1024 source points each, with extra independent conditional quadrature coordinates (no physical trajectory or purchase):

| Root | Full signed total display | Full-orbit integrand RMS display | Single orientation total | Single orientation RMS |
|---|---:|---:|---:|---:|
|8751|+2.04246e-11|1.25263e-9|−1.35848e-10|6.89099e-9|
|8752|−1.38271e-11|1.14143e-9|+6.61498e-11|4.16738e-9|

Estimates fluctuate around zero. The whole true quadratic wedge appears far smaller than the generic 131µ upper price, but the actual signed values and RMS are mathematical cubature displays, not certified population moments. No sign or full gate improvement from these samples.

## Exact source-Gaussian leading contraction

Set r_i=.7x_i−Π(x³)_i/6, r_a=d_p x_p r_q+d_q x_q r_p, r_b=r_r. The leading proposal-only residual e≈h r. Replacing each K e by e and J by its continuous first-order comparator J_c, the signed quadratic expression is
  Q0=h³ Σ_i c_i (2+d_a+d_b) Eν[f·(conj(r_a)∇r_b−r_b∇conj(r_a))].
This is only a comparator (not a bound on Q). Its exact source Wick integral at ν=(K+1.8)^−1 is computed without expanding full eighth-degree products: build r_a,r_b and their directional derivatives D_f, apply Wick contraction to matching degrees (even 2/4, odd1/3), then sparse opposite-mode moment pairing. Fourier f coefficients −9(p·q)/50. On 1,999,678 accumulated guarded calls, mean/h³ lies in [.0987903596215362,.0987903892614733], hence +9.8790e−11. Long-double check, positive absolute mass record and rounding cushion 1e−8 exceed accumulation error. Cubic projection preserves source mean; a variance or gate bound would need additional work. This sign cannot be transferred to the actual Q.

## Rigorous next strategy

Expand the exact estimator in three residue components det, βU, α1_(ell<0)·(OU derivative); primary, outer-K and inner proposal gate scalars are each orbit-invariant. Products are polynomial after factoring these scalars, and the complete leg/orbit sum must precede Cauchy. A raw polynomial coefficient guard and same-source cross-contractions can price each factored product under a joint *linear proposal-chain* Gaussian, preserving degree/independent noise strata. For β, use min(1,|ell|); for other gate factors ≤1. True nonlinear centers require directed Taylor shift correction (nested levels different); true density and gate costs remain. Leading exact source-only mean above is a small check of this approach, not its finished high-order second-moment implementation. Previous generic L4 bound remains the only certified broad wedge upper price. Do not label this development as sign, four-step or preparation PASS.

Reproduce:
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u mh_weak_B_fourstep_signed_quadratic.py
 g++ -O2 -std=c++17 mh_weak_B_fourstep_quadratic_leading.cpp -o /tmp/mh_quad_leading
 /tmp/mh_quad_leading > MH_WEAK_B_FOURSTEP_QUADRATIC_LEADING.json

## Combined frozen preparation commutator and a strict deterministic subterm

For the frozen average H (same actual 8351 M/D/b, times 48/52/56/60), self-adjoint K gives the telescoping identity
  <H,a* K⁴b−b K⁴a*> = Σ_j <K^j a,[H,K]K^(3−j)b>.
Thus combine J_H=J+[H,K] with score T_H=T−(H(y)−H(x)); actual preparation difference δH remains separate. Existing exact_H implementation and numerical value fixture agree (see combined JSON). There is no change of the reference main, since the c-summed reference F4 cancels. The same exact quadratic insertion identity holds replacing J with J_H.

Combined actual signed QMC results at the same two mathematical roots, full orbit:
8751 +1.93201e−11 (RMS1.16072e−9), 8752 −1.20379e−11 (RMS9.78716e−10). Again not strict population sign. Single orientation totals −5.00519e−11/+5.68322e−11. In the leading source comparator, replace f by f−∇H, since [H,I+hL] has skew derivative −2h∇H·∇ and its stationary adjoint compensation. Physical gradient export from exact_H: 3515 terms, finite-difference gradient check 3.42e−9 (not its coefficient guard). Same sparse Wick contraction computes mean/h³ [.0900491330330524,.0900491759951186], +9.0049e−11 (3,028,243 calls).

A separate strict deterministic-only quadratic price is available. At fixed position, under ν the three real spatial gradients are independent Gaussian with equal variance sigma_g²=Σ K_i s_i/3 (exact cubic symmetry), so E[(Σ_j ∂_j x²)^4] interpreted as E[(Σ_j (∂_j x)²)^4]=945 sigma_g^8. Projection is contractive and spatial Jensen yields
  ||f||_(L4 μ;Hilbert) ≤ .02 sigma_g² (945 cap)^(1/4).
As t_f=f·η/2, conditional normal fourth moment plus accepted edge reversibility gives ||T||_(L4 M) ≤ 2||t_f||_(L4 μq) ≤ sqrt(2h) 3^(1/4)||f||_4.
Actual H proposal difference (physical normalized exact cubic/linear coefficients; linear proposal plus all degree3 actual mean-shift Taylor terms) gives ||ΔH||_(L4 M)≤.15875180; hence ||T_H||_4≤.48914465 (J alone .33039285). We use the wedge pointwise factorization conj(u_x)Δv−v_x conj(Δu), and Hölder exponents 4,4,2:
  |<u,J_H v>| ≤ ||T_H||_4 /sqrt(2) [||u||_4 sqrt(D_K(v))+||v||_4 sqrt(D_K(u))].
Stationarity and reversibility imply contraction for both ||K·||_4 and sqrt(D_K(K·)). Substituting the prior strict first-order deterministic primal residual r bounds, all actual K propagations of **only** e_det=h r_a/b yield
  |Q_det(J)| ≤ .217062 micro,
  |Q_det(J_H)| ≤ .321359 micro.
These bounds include the true accepted-edge score and true K on the deterministic residual functions; they are not a bound on Q for actual e. Gate correction, h² residual and mixed products remain open, as does dual propagation and actual preparation. This subterm uses only already frozen source mathematical coefficients and explicit directed upper moments, no extra acquisition, fit or scientific gate change.

Additional reproduction:
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u mh_weak_B_fourstep_signed_quadratic_combined.py
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u mh_weak_B_fourstep_quadratic_leading_Hexport.py
 g++ -O2 -std=c++17 mh_weak_B_fourstep_quadratic_leading_combined.cpp -o /tmp/mh_quad_leading_combined
 /tmp/mh_quad_leading_combined > MH_WEAK_B_FOURSTEP_QUADRATIC_LEADING_COMBINED.json
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u mh_weak_B_fourstep_quadratic_score_bound.py
