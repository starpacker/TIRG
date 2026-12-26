# Continuous OU conditional polynomial projection, without latent Monte Carlo

This is a second-order polynomial component of the original nonlinear sign-mixture likelihood on a common reversible OU reference, with explicit comparison preparation ν3. It is not a camera KL, stationary likelihood or cross-scale certificate. No confirmation acquired. The full exponential remainder, stationary prep mismatch, radial stabilization in the likelihood, normalization, camera tails and arithmetic are explicitly outstanding.

## Dynamic cubic × quintic Wick contraction

The time-even sign-odd local Girsanov term is T(Y)=D_o·QY/2−D_e·D_o/2−div(D_o)/2. In retained momentum notation, let d(i,j) be the quadratic marked drift kernel when i+j is retained, zero otherwise, c_b=b+b³/6. On a momentum-conserving ordered tuple:
- degree 1 coefficient: −[(q0−c1)c_b+tr(∂D_o)/Y0]/2;
- degree 3: (1/6)Σ over choice of single i (q_i−c1)d(j,k)−c_b/12;
- degree 5: (1/120)Σ over ten pair choices d(i,j).

For Gaussian conditional covariance v, raw mean-polynomial cubic coefficient is t3+10Σ_p v_p t5(k,l,m,p,−p), linear coefficient t1+3Σ_p v_p t3(0,p,−p)+15Σ_{p,q}v_pv_q t5(0,p,−p,q,−q). Compute ranks1/2/3 by derivatives with respect to the six observed mean modes. Use 7009 momentum triads, 30 and 874 terms for the sparse rank-one visible contractions, 468 and 12472 terms for rank-two. Rank-three visible-independent part cancels by reversal; the quadratic-in-visible-mean part is retained. The local Fourier kernel independently matches direct FFT to 1.1e−19. In a conditional test, exact rank1=6.23742e−6, rank2=−4.68965e−5, rank3=1.24881e−8, total −4.06466e−5. Independent 512 antithetic-reversal probes −7.56384e−5 ±2.02916e−5 (1.72 SE); rank-three constant removal/reversal/zero-visible audits <7e−19. Ordinary arithmetic still not directed-rounded.

In two new polygonal matched 8×4 rows, full second-order dynamic correction improves beyond endpoint-only control by 1.22× and 2.30×; total density variance improvement 9.95× and 10.17×. Leading derivative control is unstable (0.649× and 7.63×); no universal gain. Preserve the negative. A further third-order derivative control is developed separately.

## Genuine continuous polynomial projection

Do not discretize the latent Brownian path to compute the expectation of the leading polynomial. For fixed observed movie C, OU conditional Gaussian mean M(t) and diagonal-in-momentum covariance
 K_k(t,s)=e^(−q_k|t−s|)/q_k−u_k(t)^T R_k^−1 u_k(s)
are explicit, u_j(t)=e^(−q_k|t−t_j|)/q_k, R the exact camera covariance incl detector noise. Nonobserved modes have the first term only. In the Stratonovich odd line integral cubic vertex Y_i(t) Y_j(t) ∘dY_l(t):
- use derivative M'_l in the differentiated mean slot;
- use ∂_t K_l(t,s) for cross-pair contractions with a residual at s;
- use half the total diagonal variance derivative, equivalently derivative of one smooth conditional correction argument, for same-time Stratonovich pairing (symmetric OU cusp contributes zero).
This follows the polygon limit of the Gaussian moment identity, and preserves stationarity/reversal of the OU reference. Split integration at the five camera frames and t=s. The endpoint cubic initial potential and dynamic cubic×quintic product now require only deterministic time-integrals, not stochastic hidden paths.

Actual frozen camera development seed519: conditional M/K agrees with discrete OU helper to <5e−16. Three/five/eight Gauss-Legendre node results agree by 6e−13 and then <1e−18. J24 independently evaluated in 14.2s, same static rank projection [1.3489290264e−7,4.8785668064e−5,0], dynamic ranks [−4.8876328856e−6,7.9475671785e−5,4.7612830292e−8]. Reversal error 5.6e−18. The polygon static term changes from 2.65787e−5 at dt=.004 to 4.57154e−5 at dt=.0005; continuous value 4.8920561e−5. Thus even the polynomial projection has non-negligible finite-step bias that is now avoided analytically.

## Explicit analytic quadrature truncation price (not arithmetic enclosure)

On each subdivided time cell, raw expectations are finite sums of exponential monomials (Gaussian singles-and-pairs expansion); at most eight factors, rates bounded by 8×84=672. For triangular t/s cells, map inner interval affinely to a fixed unit interval. The outer integrand has a linear length Jacobian and an exponent whose s-rate is at most 672. Each frame cell width .004, half-width exponent <1.35. For J-node Gauss-Legendre use the Taylor polynomial through degree 2J−2 for the exponential; multiplication by the linear Jacobian still has degree ≤2J−1. Exactness on polynomials and positive quadrature weights give an absolute remainder bound 2*length*B*exp(1.35)*1.35^(2J−1)/(2J−1)!. Sum inner and outer errors over the disjoint cells, total lengths/window area <<1, with generous aggregate prefactor 32. The exponential factor <4.

On camera amplitude cap 2, R inverse norm ≤600: sampled OU AR1 Toeplitz spectral floor is at least tanh(q*.002)/q ≥ .002−q²*.002³/3 >1/600, and detector noise is positive. Observed q>11, mean exponential coefficient sum <600 and covariance coefficient sum <600 (unobserved covariance ≤1/q). One differentiated slot multiplies by ≤84. Exact source rational ν3 coefficient magnitude sum bounded by 2000 after expanding Wick pairs; raw endpoint and line polynomial masses each <10000. Dynamic raw polynomial mass <30,000,000 by the retained mode count 123 and |d|<1.3; Gaussian pair partitions at degree ≤8 ≤764. Thus coefficient bound B=10000×30000000×84×764×600^8. Rational outward majorant:
    32 B * 4 * (27/20)^(2J−1)/(2J−1)!
At J24 analytically ≤2.138e−13; J28 ≤4.804e−26 for this continuous polynomial component on the cap. This is a conservative analytic **time quadrature truncation** bound. It does not include floating-point evaluation of nodes/weights, R inverse, coefficients or sum; and does not price the cap tail or nonpolynomial likelihood. No physical KL certification follows. Source continuum_quadrature_bound.py preserves exact rational coefficient receipts.

Next: quantify the total *conditional projected polynomial remainder* and actual stationary preparation error using the previously proved signed Hellinger/entropy bridge, rather than expanding arbitrary powers indefinitely. Independent Gaussian outer leading-term diagnostics can determine whether a higher-order deterministic projection is worth its cost. No claim of a 3D slope or Gate D.

## First inner-MC-free signal check

Two independent sets of 32 noisy OU camera movies, analytic hidden projection of A_e + A_e E_e + A_o E_o (including the continuous static and dynamic odd terms). The signed polynomial square averages are 1.4410e−8 ±5.6702e−9 and 7.8780e−9 ±4.2845e−9 (ordinary outer standard errors, J3 time diagnostic). Individual square terms are considerably larger: A_e 3.3995e−7/1.7362e−7, endpoint odd product 9.9860e−8/4.6589e−8, dynamic odd product 1.2729e−7/5.9397e−8. Cancellation is essential. These are the first continuous inner-noise-free development estimates of this particular leading polynomial, close in order to the old OU interpolation coefficient but NOT estimates of the physical KL; omitted terms, normalization and ν3 prep remain material. The result justifies pursuing actual signed remainder control rather than more blind Monte Carlo. Code continuous_poly_signal.py.

Third-order endpoint weighted derivative product U A_o T_o is projected via exact Gaussian quadratic tilt derivative of the cubic-product projection. On two new 8×4 polygonal rows it alone does not help (gain .979/.889). Combining it with leading score correction gives 4.62/5.83× versus raw derivative, compared with leading alone 3.72/4.95×. This small incremental gain does not justify indefinite higher-order expansion. Derivative step-size checks <9.2e−13. Code triple_mass_control.py.
