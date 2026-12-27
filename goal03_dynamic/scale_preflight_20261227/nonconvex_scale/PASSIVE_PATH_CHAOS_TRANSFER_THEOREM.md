# Direct Gaussian-chaos moment transfer for true stationary passive paths

Original finite-cutoff R3 passive model, physical external field zero, fixed cameras. This is a strict reusable moment-transfer theorem, not a completed true weak-response or scale certificate.

## Gaussian quadratic envelope, without the old L4 penalty

Prior exact path likelihood R=dP_mu/dP_gamma is Z^-1 exp[(H0+HT)/2+integral W]. Using the existing deterministic quartic/sextic concave-envelope bound, choose s_H,s_W, obtain
    R <= exp(c_H + T(w0+c_W))/Z * exp[ s_e(X0²+XT²) + integral b·X² ],
at p=1, with s_e=a_H/2 and b_i=a_i. Thus for any Hilbert-valued polynomial P of the path,
    E_mu ||P||² <= C_tilt E_gamma_tilt ||P||².
The tilted law is Gaussian, not a replacement of the physical diffusion; quadratic likelihood envelope upper bounds a nonnegative integrand.

Represent the OU path as a linear functional of an isonormal Gaussian on its Cameron-Martin driving space. The normalized quadratic tilt is exp(1/2 <Z,A Z>), with symmetric trace-class A, block diagonal by independent real modes. For scalar q and b, s, using stationary OU covariance G(u,v)=exp(-q|u-v|)/q:
    ||A_q||_HS² = 4[b² (T/q³ -(1-e^-2qT)/(2q⁴)) + 2 b s (1-e^-2qT)/q³ + 2s²(1+e^-2qT)/q²].
This preserves the signed b*s cross term. Let H_A²=sum over real modes (not duplicate complex independence), a_A=max_mode ||A_q||_HS. If a_A<1, tilted relative covariance R_G=(I-A)^-1 satisfies ||R_G||op<=rho=1/(1-a_A), ||R_G-I||HS<=D=rho H_A. This also applies to any finite restriction of the path coefficient tensors. Exact partition product for C_tilt via the previous 2x2 scalar Riccati/Feynman-Kac solution, positivity and denominator proved by rational Taylor intervals. No empirical moment estimate enters.

## Dimension-free finite polynomial degree norm transfer

Expand P=sum_{n=0}^d P_n in original Gaussian orthogonal chaos; a_n symmetric Hilbert-valued tensor with ||P_n||₂²=n!||a_n||HS². Under tilted Gaussian X'=R_G^(1/2)X, Wick generating function factors into the new Wick exponential and exp[tᵀ(R_G-I)t/2]. Therefore old rank n maps to rank j=n-2k by k covariance contractions. Cauchy in tensor Hilbert space gives
    ||new P_{n→j}||₂ <= [sqrt(n!/j!)/(2^k k!)] rho^(j/2) D^k ||P_n||₂.
Triangle across source ranks, orthogonality across output ranks. Define nonnegative (d+1)x(d+1) matrix B with that entry at (j,n), else zero. Then
    ||P||_(L² true passive path) <= sqrt(C_tilt) ||B||op ||P||_(L² stationary auxiliary OU).
All statements allow Hilbert-valued P, including joint camera metric after exact whitening. No ambient-dimension penalty beyond the computed covariance perturbation. For finite multiple time integrals extend via L² limits of Gaussian chaos polynomials of bounded degree where integrable; exact covariance structure remains on full path.

Numerical optimization only chooses rational envelope parameters. Independent certifier uses exact rational exp intervals, covariance HS square, rational outward square roots, and exact LDL positive pivots of lambda² I−B_upperᵀB_upper, with B_upper entrywise outward. Nonnegative entries imply domination of operator norm. Verified strict L2 transfer factors:

| m | T | degree | upper |
|---|---|---|---|
|1.5|.004|6|2.445|
|1.5|.004|8|2.512|
|1.5|.004|12|2.658|
|1.75|.004|8|2.695|
|1.5|.016|6|10.564|
|1.5|.016|8|12.488|
|1.5|.016|12|17.496|
|1.75|.016|8|17.184|

For example at same m1.75 T=.004 degree8, previous p2 likelihood bound plus Gaussian hypercontractivity would transfer by sqrt(4.874756)*3^4≈178.84, new <=2.695 (~66x smaller). At m1.5 T=.016 degree8 old sqrt(27.194766)*3^4≈422.4, new <=12.488 (~34x smaller). This is a major improvement in the mathematical *error pricing tool*, not evidence those errors themselves meet final camera tolerance.

Independent finite 257-point Gaussian covariance quadrature checks analytic Green function to numerical precision and 9-frame relative covariances consistently below certified H_S and rho, plus 20 independent two-dimensional degree12 polynomial norm comparisons. Exact certificate does not depend on these numerical audits.

## Relation to current conditional correction

For the true conditional Duhamel approximation one must still compute actual reference polynomial remainder norms (with signs and time slots), then apply the new transfer rather than old generic L4. This can make a short interval residual bound viable. No inferred actual M amplitude until the physical remainder, stationary source and finite weak-drive fees are covered. No change to original Gate D or h_ext. The 89-group first passive mixed conditional stream has completed, stationary first resolvent mean cancellation <=1.87e-20 per coordinate, and 5559 nonconstant even orbits /562373 sparse entries. B-derivative resolvent was built in 22 chunks; joint first correction metric aggregation is in progress. These are purely auxiliary response polynomials.

Completed all 89 streamed groups (835.7s) plus 22 B-resolvent chunks. Joint M1 Gaussian reference at m=2.974: op .241417, HS .302048 (M0 op4.514495, HS6.011502; M0+M1 op4.464251, HS5.941392). All 390168 odd orbits before covariance, signed rank contributions preserved. M1 Wick covariance conversion to mass1.75: op .649941, HS .730127, direct physical comparison-times-.508 diagnostic fee .58290 via op, .65481 via HS. No outward certificate of this new tensor yet; M1 not full actual dynamic difference. The reference correction is materially smaller than M0 but true density conversion and error still matter. Stream/derivative/metric raw checksums saved in manifests; exact code committed. A further projection onto the previously certified stationary dual generator basis can target M1 directly without brute path sampling.
