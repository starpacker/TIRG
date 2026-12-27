# Actual fourth-chaos moment basis and samplewise quadratic null

Original physical stationary R3, fixed noisy camera A, zero physical external field. No finite-drive or scale PASS. This extends CONDITIONAL_CAMERA_NUMERATOR_ROUTE, moving from abstract Hermite rank to a reduced actual moment basis and a practical quadratic cancellation.

## 1. Exact samplewise quadratic null, despite unknown mean coefficient

Let F(C,Y) be the jointly time-reversal/inversion paired weighted weak score of the prior report; Y is the independent centered conditional reference bridge. Then N(C)=Z^-1 E_Y F(C,Y). For every fixed Y choose ANY polynomial Q_Y(C) of degree <=3 with integrable coefficients; it may be obtained from a frozen trial rather than true h and ell. Because E_Y Q_Y is a polynomial of degree <=3 and the **actual** N has exactly zero coefficients there,
    N = Z^-1 Pi_(>=4)^gamma E_Y [F(C,Y)-Q_Y(C)].
Thus ||N||_(L² gamma_C) <= Z^-1 ||E_Y[F-Q_Y]||_(L² gamma_C). A pointwise subtraction without the final global Hermite projection is NOT an unbiased conditional mean estimator, and subtracting Q_Y inside physical posterior expectation without accounting for weights is invalid. This is an upper-norm route; inverse physical density floors and actual tail must still be used separately for KL.

For smooth frozen trial P(X)=exp(J(X)) Sbar(X), take Y independent of C and M(C) linear. The coefficient of r² of P(Y+r M) is
    exp(J0)[S2+J1 S1+(J2+J1²/2)S0].
The difference of this coefficient for M and its reversal, divided by two, is an exact quadratic polynomial in C, no extrapolation or target fit. Analytic directional jets of H,W, physical b_c,d_c and path score; 7-node exact coefficient extraction for degree<=6 endpoints. Finite mesh implementation is diagnostic; true polynomial property preserved.

Seed649, m_ref=2.974, 8 reference movies x24 independent bridges: raw weighted SD610.84, joint99.299, quadratic-subtracted high remainder67.757 (81.27x variance vs raw, 2.148x vs joint). Some cameras worsen; not an automatic efficiency gain after extra evaluations. Finite derivative audit second difference at radii .05/.025/.0125 matched derivative with RMS .007219/.001805/.000451, zero point replay error3.07e-12. Trial conditional means are still noisy and are NOT the true physical numerator. To move from joint sample RMS to squared conditional mean, use independent paired residuals; exactly E_C E_Y1,Y2[G(C,Y1)G(C,Y2)]=||E_Y G||². U-statistic over distinct pairs is unbiased for that trial quantity (negative sample values allowed); then global Pi contraction gives a true upper only when actual score approximation error and population integral are priced. Small existing diagnostic remains unresolved; raw paired estimates archived, no formal confidence.

## 2. Improved frozen Hodge potential replay and additional residual correction

Scalar-only exact polynomial quadrature replay of frozen h0+h1, centered SecondLead+residual fit, with no retraining. On 16 independent Gaussian fields scalar h matches old full quadrature exactly, ell max discrepancy1.78e-15; ~2.9x faster. The separate first attempt divided the h1 linear p=1 term twice by m; corrected after noticing qY contributes m, and exact replay passes. No prior physical result changed.

Same first four cameras and latent bridges from seed649, n24 each (camera and weight arrays exact match). Old raw/joint/quadratic/remainder SD510.049/118.822/102.753/85.365; new frozen Hodge 510.072/118.853/102.961/84.308. Paired old-vs-new RMS14.471/5.258/5.828/3.395. This is encouraging empirical trial stability but conditional noise and grid bias dominate; no physical score error certificate and no reason to spend more repetitions on old trial.

Independent compact Hodge correction seed651, train192 and held192 actual passive Gibbs fields. Target exact algebraic vector residual R1=-F1 C. Fit only gradient and exact skew-divergence features: existing odd gradients plus generic odd scalar times z²/total energy/first shell energy; F0 skew fields and F1 itself and scalar multiples. For skew F1, δ_mu F1=R0−grad h1−R1; δ_mu(P F1)=P δ_mu F1+F1 grad P. Held base R1 L2 .113637/L4 .178594; gradient-only best L2 .077388; joint cutoff1e-6 held .062137/.094968 (1.83x L2,1.88x L4). Train .055248. Modest gain, not sufficient to replace prior certified .508; do not promote the new fit unless polynomial moments can be priced independently. No new active experiment.

## 3. Exact actual quartic signed-moment orbit basis

Let theta(W,t) be E_mu[S product_(j=1..4) C_(k_j,t_j)] for actual original weak g coefficient. Since signed moment differences through degree3 vanish, additive independent Gaussian detector contractions vanish at degree4, so these signed raw quartic moments equal the latent no-detector signed quartic moments. Noise nevertheless remains in the covariance metric; never equate noisy KL to noiseless KL.

Spatial translation requires sum k=0. Spatial inversion relates W and -W (moments real after conjugation); commute identical slots; stationarity permits subtracting min t; time reversal t->max t−t negates signed moment. Enumerate all sorted momentum multisets of size4 from six visible modes summing to zero and all 5^4 tuples. Canonicalize sorted (k,time-min) vector vs spatial conjugate; compare reversed canonical vector. If identical, coefficient must vanish; otherwise one signed orbit representative. Exact count:
* 3 single-mode power blocks, 23 independent time-odd orbits each = 69;
* 3 cross-mode power blocks, 84 each = 252;
* two conjugate mixed quartet blocks share 106;
* total **427 independent raw fourth-moment coordinates**.
In particular the nominal insertion reference has no single-mode quartet blocks, yet these 69 coordinates cannot be assumed zero in the actual physical model. This is a concrete warning against using the reference leading tensor as a complete physical upper.

The Gaussian Hermite fourth norm is theta^T Q theta, with block contributions (1/m_W) M_W^T (tensor product of S_k^-1) M_W where m_W=product of identical-momentum factorials and M_W=U_W theta is the raw moment tensor. Q=sum U_W^T tensor(S^-1) U_W/m_W. Unlike coefficient tensors, raw moment norm divides by m_W. Floating metric eigenspectrum 1.2679e4 .. 1.5487e11, condition 1.22e7. The frozen nominal insertion score scaled by .02² in amplitude replays stationary orbit identities to max spread 4.07e-20 in its raw moment tensor and squared norm .2092255053346 versus stored .2092255053353 (relative 3.33e-12). This is *only* reference precision calibration, not actual physical weak-g coefficient.

certify_quartic_metric_trace.py validates exact combinatorial map and trace Q<=2.552867611417e12: rational nominal inverse rounded down to 1e-20 grid, 54104 pair terms; each four-product absolute error <=4*5001³/1e20, then prior noise/covariance inverse tensor allowance inflated to 1e-10. Thus even if all 427 actual raw moments have independently certified absolute errors <=6e-10, quartic projected norm error <=.019810, enough for a few-percent benchmark relative to nominal .457. This is a sufficient (not necessary) conservative precision budget; individual raw moments are very ill-conditioned. **Use covariance-whitened signed moment witnesses**, not brute raw moment estimation with uniform absolute accuracy. Higher even chaoses remain independent and require a separate bound; this is not yet actual quartic amplitude or KL.

Next: freeze quartic metric whitened witness basis, measure joint low-degree coefficients using actual stationary cancellation, subtract a samplewise quartic polynomial to isolate >=6 Hermite tail; do not discard the 69 extra single-mode coordinates. Actual high-chaos score residual needs priced h/ell and trajectory approximation. None of the new diagnostic screens changes the zero physical external field or sealed confirmation.
