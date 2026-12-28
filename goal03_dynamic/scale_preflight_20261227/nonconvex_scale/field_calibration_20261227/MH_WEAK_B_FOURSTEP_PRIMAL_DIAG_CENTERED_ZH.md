# Actual K primal residual tightening: negative certificate

Frozen R3 h=.001, three original triad legs, no physical acquisitions or new fit. This is separate from the strict 18 signed fixed-dual corrections in MH_WEAK_B_FOURSTEP_DAMP_DUAL_ORBIT_ZH.md. It does not certify the actual dual residual or full four-step coefficient.

For a=x_p x_q and b=x_r (nonzero nonopposite Fourier modes), the actual one-step residual relative to damping d_a=d_p d_q, d_b=d_r is e=Ku−d_u u. For conditional proposal m=x−hG, U=u−Q_0u, and r(x)=E_q[1−alpha], exact OU integration by parts gives e=Q_0u−d_u u+r(x)U+2h E_q[alpha 1_(ell<0) grad ell · inverse-OU gradient of u]. We preserve the nonlinear h² mean term and the actual local-log + squared cubic drift term. True μ integration is bounded by the existing ν1.8 density envelope.

Conditional harmonic log ell_h=b(x)·Z+Z^T C Z+c(x). Conditional rejection for scalar normal mean μ0 and variance v0 is explicitly bounded around r0=.045 (display .04529391174027). Separate its linear noise coordinate z and independently centered orthogonal quadratic part. Lipschitz price for axial/cross terms uses E|z²−1|=4φ(1), E|zw|=2/pi. Replacing ||b|| with sqrt(v0) costs sqrt(2/pi)|v(x)−v0|/sqrt(v0). For independent orthogonal quadratic residual, normal-smoothed rejection second derivative bounded by sqrt(2/pi)/sqrt(v0), costs its variance/2 times that bound. Source conditional mean and variance deviation are centered diagonal degree-2 Wick forms. The true remaining log correction uses the guarded polynomial local-log and quartic-log JSON and a vector-chaos product upper for N_y²−N_x². No acceptance indicator is assumed independent. Absolute gate terms are priced separately, not added as if orthogonal polynomial degrees.

For raw homogeneous degree-d source chaos P, diagonal quadratic Q=sum_i q_i:x_i x_{−i}:, exact Gaussian product contractions R1,R2 obey:
  ||(PQ)_(d+2)||² = ||P||² ||Q||² + ||R1||²/d + ||R2||² (for d>0);
  (PQ)_d=R1, (PQ)_(d−2)=R2.
R1 multiplies each Wick coefficient by 2 sum_i q_i s_i across its indices. R2 contracts every unordered opposite-momentum pair with 2 q_i s_i s_j. This materially reduces the centered conditional rejection product bound; the h² tail still uses generic contraction inequalities.

Actual one-step upper bounds (source Gaussian exact-rational Wick coefficients, remaining directed 50-digit arithmetic plus guarded input norm JSON):

|leg|a L2|b L2|a L4|b L4|
|---|---:|---:|---:|---:|
|0|.001434555|.001688250|.010258045|.007836090|
|1|.001716086|.001882067|.012334823|.008600231|
|2|.001502081|.002811897|.011981535|.010938472|

Because K is a stationary Markov contraction, the two nonzero quadratic error insertions can be bounded with these L4 norms and the prior true J edge-score square bound .0455, using ∑_i |c_i| sqrt(.0455) (2+d_a+d_b)||e_a||_4||e_b||_4. That price is conservatively <131 micro (display 130.272 micro), already much larger than the ~4.466 micro remaining reference C margin before preparation and dual approximation. Therefore this tighter generic norm route remains insufficient. The bound does not imply the actual quadratic correction is large. It is not a new population sign proof. A useful next approach must preserve additional signed structure or derive materially tighter conditional weighted residual norms; brute enlargement of the frozen trial set is not evidence.

Reproduce:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u mh_weak_B_fourstep_primal_residual_diag_centered.py
Inputs MH_WEAK_B_FOURSTEP_LOG_LOCAL.json, MH_WEAK_B_FOURSTEP_LOG_QUARTIC.json (their own C++ coefficient guards) and mh_augmented_direction_covariance.py unchanged. No sampling required.
