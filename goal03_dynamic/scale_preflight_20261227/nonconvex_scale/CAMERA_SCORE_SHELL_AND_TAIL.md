# Observed weak score: exact reference shell integration and physical rare-tail certificate

Original R3 passive Gibbs/continuous stationary dynamics; fixed noisy camera A; zero physical external field. This is a development calculation, not a finite-drive KL or cross-scale Gate D pass.

## 1. Reference score shell integration

Extend PASSIVE_OBSERVED_DENSITY_LOWER with 512 independent three-mode energy boxes. Each five-frame proper complex mode has independent Gamma(5) energy after whitening. Box edges 0,3,6,9,12,16,20,25,30; outward conditional Jensen physical denominator lower on every box, minimum 2.0784e-9. The containing spherical lower can be used when stronger.

Use the exact nominal rounded frozen covariance and fourth Wick score from density_filter_movie/score.py as calibration only, NOT the true density numerator. Enforce time antisymmetry algebraically. Under independent radial rescaling by sqrt(r_k) in each of three modes, a quartic Wick tensor contributes its scaled Wick4 part and Wick2 contractions of each opposite-mode pair, with factor r_remaining (r_removed−1). Double contractions vanish by time antisymmetry. Sum all remaining equal Wick2 blocks before evaluating the cross terms; unequal momentum blocks orthogonal. The polynomial of radial scale of the squared Gaussian norm is a sum of signed monomials c_d product r_k^d_k. Integration on observable energy intervals replaces each monomial by c_d product Gamma(5+d_k) interval probabilities. For the common sphere use Gamma(15+sum d). Signed cross terms are evaluated before rounding, not independently overcharged. Exact nominal fractions, interval exponentials, outer 1e-30 grid. The total equals the unconditioned reference squared norm 3.347608085365623e-8. Actual covariance is extremely close but the nominal score calibration is not the physical numerator (even with exact covariance).

| Nominal reference charge | squared norm |
|---|---:|
| unconditional | 3.34761e-8 |
| central sphere up to E=60, inverse physical denominator floors | <=1.30606e-6 |
| three mode energy boxes, inverse physical denominator floors | <=5.36475e-7 |
| outside sphere E=60 (reference only, unweighted) | <=7.61876e-18 |
| outside boxes (reference only, unweighted) | <=7.07087e-15 |

Box integration reduces the conservative denominator charge 2.43x. The physical numerator approximation error is still unpriced, and these numbers must not be used as physical KL bounds.

## 2. Actual physical rare-tail bound without introducing a new field

For weak drive score S and noisy passive movie C, s_A=E_mu[S|C]. Let E(C) be the actual auxiliary Gaussian camera energy (true covariance, not rounded). Conditional Cauchy and Holder, p>=2, give
    E_mu[s_A² 1_(E>E0)] <= ||S||_p² P_mu(E>E0)^(1−2/p).
Earlier exact physical path L2 density ratio <=98 at m=2.974 implies P_mu(E>E0)<=98 sqrt(P_Gamma(15)(E>E0)). The unchanged camera Gaussian detector cancels in this path ratio.

Unshifted direct semigroup estimates on d=div_mu b give a valid but very weak tail fee. Better: use the existing hidden uniform translation gauge c=206/5, which leaves camera C pathwise unchanged, not a physical source adjustment. b_c=b+c DB0 e0, h_c=h+c B00, G=grad h_c. The translated g² drift −c²X/2 is gradient and its stationary signed path response is zero. Thus the centered S_c has the same conditional projection as S.

Write A=−DB0=K+1+Pi F² Pi/2 >= I. Differentiate Lh_c=div_mu b_c in the real orthonormal coordinates:
    L G − A G = div_mu (D b_c)^T − A b_c.
Test by |G|^(p−2)G. The derivative weight matrix M(G)=|G|^(p−2)I+(p−2)|G|^(p−4) GG^T is positive. Integrating by parts gives equality of the quadratic gradient/curvature energy of G with its pairing against the transposed D b_c and b_c. Cauchy in the combined weighted energy yields
    E |G|^p <= E |G|^(p−2) [(p−1)||Db_c||_F² + b_c^T A b_c].
Then Holder and A>=I give the dimension-independent direct gradient estimate
    ||G||_p² <= (p−1)||Db_c||_p²
              + ||(1+K)^(1/2)b_c||_p² + (1/2)||F b_c(field)||_p².
Localize/truncate the test; the semigroup gradient estimates in WEAK_SCORE_MARTINGALE already give finite every p moments and permit the limit. No d=b·B overcharge. h_c is odd under inversion, hence Poincare on sign(h_c)|h_c|^(p/2) implies ||h_c||_p <= (p/2)||G||_p. Reverse Poincare gives ||grad ell_c||_p <= pi/2 ||(b_c−G)·G||_p.

For the adapted martingale S_c= sqrt(2) integral [H a+J G−grad ell_c] dW, H=h_c(X0)+(1/sqrt2) integral G dW, J=(1/sqrt2) integral a dW, a=b_c−G. The elementary Ito moment inequality ||integral f dW||_p <= sqrt((p−1) integral ||f||_p² dt) follows by differentiating E|M|^p and Holder. Thus
    ||S_c||_p <= sqrt(2(p−1)T) ||a||_(2p) ||G||_(2p)
          * [p+2 sqrt((2p−1)T/2)+pi/2].
Use ||a||_r <= ||b_c||_r+||G||_r. Exact Gaussian comparison at m=1.75 density sup<4. Gaussian hypercontractivity of polynomial degree d gives ||P||_p <= (p−1)^(d/2)||P||_2, also Hilbert-valued by component Minkowski; comparison pays 4^(1/p). All reference Wick L2 norms exact rational: coefficient w_ij=(K_i+K_j−K_(i+j)−c)/2 for retained i+j, mean b_c0=-c+sum_i w_(i,-i)v_i, quadratic mass 2 sum_ij w_ij²v_i v_j. For F b_c(field), rank3 mass = 2 V sum w² v_i v_j + 4 sum_i v_i (sum_j w_ij v_j)²; rank1 mass = sum_i v_i (mean+2 sum_j w_ij v_j)². This is just symmetrizing the three indices and Wick contracting. Exact mean 0.368307; Gaussian squared norms b_c 7825.285, Db_c 420044.280, weighted b_c 348040.531, F b_c(field) 89618.580. No sampling.

The certified tail fees on the *unscaled* actual weak response squared norm, conservatively rounded in this table:
| E0 | centered bound | unshifted bound where computed |
|---:|---:|---:|
|180|0.003649|3.954e15|
|190|6.383e-5| |
|200|1.099e-6|3.791e12|
|210|1.861e-8| |
|220|3.111e-10|2.426e9|
|240|8.379e-14|653250|
|300|2.519e-25|1.015e-5|

At E0=220 the actual extreme tail is now rigorously negligible at the weak coefficient benchmark, whereas the ordinary unshifted fee is useless. This does not yet certify all tails beyond E=60: intermediate energy shells and actual central signed numerator are the bottleneck. Weak expansion coefficient includes g^4/2; no error claim at finite g. No new active trajectories, no confirmation access, no mass/field change.

Reproduction: run certify_passive_camera_energy_boxes.py, certify_reference_score_shells.py, certify_physical_weak_score_tail.py, certify_centered_weak_score_tail.py in this directory. Existing score.py and rational density helper dependencies remain archived. The JSON records exact-grid upper tail values; displayed decimal approximations in the report are rounded conservatively.
