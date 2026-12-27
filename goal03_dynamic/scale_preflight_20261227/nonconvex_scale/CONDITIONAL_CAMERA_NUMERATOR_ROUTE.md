# Actual passive camera numerator: conditional symmetry, fourth-chaos selection, and tilted tail

Original R3 continuous stationary physical model, fixed noise and camera A, zero physical external field. No finite-drive or cross-scale PASS. This work addresses the actual signed weak camera numerator, rather than repeating the nominal reference score.

## 1. Exact conditioning identity and useful cancellation

Let P_gamma be the stationary auxiliary OU path and original independent detector law; passive physical path density R=exp(J)/Z, with J=(H(X0)+H(XT))/2+integral W, as proved in PASSIVE_PATH_COMPARISON_AND_PICARD. Actual weak response S (or exact compensated hidden uniform translation S_c) is even under field inversion and odd under path time reversal. J is even under both operations. For noisy observed movie C, define the Gaussian posterior mean M(C) and centered independent bridge residual Y. The exact signed density numerator relative to gamma_C is
    N(C)=E_gamma[R S | C]=Z^-1 E_Y[P(M(C)+Y)],
    P(X)=exp(J(X)) S(X).
In the same camera posterior, Y and -Y have identical laws; the reversal R_t Y also has the same law, because the five-frame covariance and identical detector variances are symmetric under reversal. Therefore for fixed C the following expression has exactly the same mean as P(M+Y):
    [P(M+Y)+P(M-Y)-P(R_t M+Y)-P(R_t M-Y)]/4.
No reference model is substituted for S. This change of variables remains valid for actual continuum paths, arbitrary square integrable P with these symmetries, and all C with nonzero Gaussian density. Use conditional independent symmetry-related draws, never count the four as four independent samples. In addition, independent hidden Fourier blocks can be reversed temporally or sign flipped, while preserving the conditional auxiliary Gaussian law. These are integration controls, not new physical interventions.

Set M_e=(M+R_t M)/2, M_o=(M-R_t M)/2. By even parity of P the joint sample is exactly the mixed central difference
    [P(Y+M_e+M_o)-P(Y+M_e-M_o)-P(Y-M_e+M_o)+P(Y-M_e-M_o)]/4.
For a smooth polynomial trial P, equivalently 1/4 double integral over [-1,1]^2 of D²P(Y+s M_e+t M_o)[M_e,M_o]. This keeps the time-odd and inversion cancellation under the physical likelihood weight rather than multiplying separately large terms. It suggests directional derivative pricing in camera-induced directions only, not full-latent score RMS. No bound on actual h/ell approximation error follows from symmetry alone.

## 2. A strictly fourth-chaos-or-higher selection rule for the actual numerator

The signed weak density derivative p_gamma N is the order-g² forward-minus-reversed camera density of the sign mixture. The physical stationary field law is translation invariant and invariant under spatial inversion (x -> -x) at each g. Thus a first moment at any nonzero observed Fourier mode vanishes. Two-point moments of different non-opposite wavevectors vanish by spatial translation; for each allowed conjugate pair, spatial inversion makes E[X_k(t) X_-k(s)] real, and stationarity then makes it even in t-s. The identical independent camera noise preserves all these statements. Therefore **every polynomial camera observable of degree <=2 has exactly the same forward and reverse expectation**, at each g, not merely in an OU law. Odd degrees vanish for camera A because translation by pi in its first direction changes the sign of all three modes (all have first momentum 1), preserving the law even at fixed g. Alternatively sign mixing removes odd degrees. Differentiating the weak coefficients under already established finite moment bounds yields
    E_gamma[N(C) H_d(C_white)]=0 for every Gaussian Hermite polynomial of total degree d<=3.
Unlike a pointwise Taylor expansion about C=0, this is an exact Gaussian **Hermite** selection rule for the actual weighted numerator. By the radial bound on J, exp(J) is uniformly bounded for a fixed finite box, hence N is L²(gamma_C), since E_gamma[R²S²]<=sup(R) E_mu[S²]. If fourth Gaussian derivatives are in L², normalized Hermite expansion gives
    ||N||²_(L² gamma_C) <= (1/4!) E_gamma ||D_white^4 N||_F².
Proof: fourth derivative squared contributes falling factorial n(n-1)(n-2)(n-3) to each chaos n>=4, at least 24. This opens an actual numerator route: compute a projected polynomial surrogate and price just the high-chaos residual, or subtract its random degree<=3 projections as exact zero-mean controls. It does not close the fourth-derivative error; it must not be used as an upper on physical KL without pricing numerator and denominator and tail. In particular the nominal lambda-insertion OU reference score is not the same expansion as true physical weak g.

## 3. Numerical feasibility of conditional sampling and controls

Matheron exact Gaussian bridge conditioning on each noisy camera movie at the declared finite time grid. All actual physical path weights evaluated by trapezoids (no active/physical new trajectories); old v2 h/ell polynomial approximations are used solely to stress variance. Time step paired .002/.001. These are diagnostic, not continuum or score certification.

Seed 202612270646, mass1.75 auxiliary, 8 movies x32 bridge residuals, old centered c=41.2:
| Control | pooled conditional SD exp(J) Sbar | variance reduction | cost normalized |
|---|---:|---:|---:|
| raw |75.7083|1|1|
| time reversal mean pair |20.5499|13.57|6.79|
| latent inversion pair |71.0953|1.134|0.567|
| joint four |10.5615|51.38|12.85|
Paired grid-difference RMS 19.3423 ->1.34912; direct numerical symmetry errors <=1e-13. Conditional means still unresolved; not a positive observed score certificate.

Independent seed 202612270647, 8x24, same reference:
| Control | SD | variance reduction | cost normalized |
|---|---:|---:|---:|
| raw |71.8317|1|1|
| joint four |11.0689|42.11|10.53|
| joint + hidden temporal reversal |11.0600|42.18|5.27|
| joint + zero sign |9.37459|58.71|7.34|
| all16 |9.35268|58.99|3.69|
Thus keep joint four for efficiency; extra hidden temporal reversal negative after cost, zero sign also inferior after cost. No more raw score replications without genuine correction.

## 4. Path likelihood polynomial screen and auxiliary mass

Seed 202612270645, 1536 stationary auxiliary OU paths each, 16 fixed conditional camera observations x128 conditional paths each, dt=.0005. J continuous formula evaluated numerically. At m1.75 log weight SD .65763, ESS fraction .8565 (conditional .842-.900); at m2.974 log weight SD .25432, ESS .93919 (conditional .929-.954). At m2.974 the centered exponential Taylor polynomial degree 4/6/8/12 empirical relative L2 weight errors .001241,5.258e-5,1.322e-6,2.543e-10. At m1.75 degree12 still .1186 and intermediate polynomials worsen due rare negative J. This is a useful **negative** for generic global Taylor; Gaussian unbounded path polynomial tails can dominate, no population convergence claim. Choose auxiliary m2.974, not a physical mass change. Next pursue exact moment/Wick or bounded piecewise weight approximation with true tail fees and first/second Poisson trial error. Use fourth-chaos selection to avoid wasting effort on terms which cancel exactly.

## 5. Strict improved true observed extreme-tail bound (not a reference tail)

The tangent envelope e^c exp(Q) for physical path R, with p=1, defines an auxiliary tilted Gaussian path. For scalar q and Q=s_e(X0²+XT²)+b integral X², the normalized tilt has exact covariance 2 u(min(t,s)) u(T-max(t,s))/W, w²=q²-4b, r=q-4s_e, u(t)=cosh(wt)+r sinh(wt)/w, W=u'(T)+r u(T). Follows from Green function of 1/2[-d²/dt²+w²] with Robin endpoints f'(0)=r f(0), f'(T)=-r f(T). Entire cosh and sinh/w series handle w²<0, no path discretization. An exact scalar Feynman-Kac partition proves existence and positivity. The Gaussian tilt leaves detector independent; camera covariance L_k is tilted latent covariance plus detector. Original auxiliary energy E= sum C_k* S_k^-1 C_k. For any t>0 with S_k-tL_k positive,
    P_mu(E>B) <= e^(c-tB) product_real M_i product_complex det S_k/det(S_k-tL_k).
Use determinant power 1 (proper complex pairs), not 1/2. The actual fixed reference energy is the original m=2.974 exact covariance, with conservative detector variance intervals. certify_camera_quadratic_tail.py uses 25-term rational Green-function series, outward 50-decimal grid, rational interval LDL determinant and full 123-real-direction partition, p=1 tangent sH=7.6,sW=9.6,t=.825. All pivots strictly positive (minimum for MGF matrices >.00116). Combined with exact centered physical weak-score Lp bound:
| E cutoff | rigorous P_mu upper | unscaled actual observed squared weak-response tail upper |
|---:|---:|---:|
|140|9.270e-37|2.814e-11|
|180|4.319e-51|1.790e-24|
Previous E=140 unscaled score tail upper 30263: this removes square-root probability loss and shifts the useful cutoff from E~220 to E~140. **This is a strict physical passive weak-score tail result; mid-energy and central numerator remain open, finite g not priced.** No claim of closing slope. The same tilted Gaussian covariance provides a potential independent conditional rejection proposal using acceptance exp(J-Q-tangent constant), with conditional Gaussian envelope normalization. Floating-only envelope optimizer archived; not used in above proof. Extreme tail now no longer warrants more effort; prioritize actual center/high-chaos signed numerator.

Reproduce scripts and raw diagnostic rows as archived. All extra experiments are numerical auxiliary Gaussian reference draws, no new physical active simulations or confirmation access.

Independent same-control mass2.974 screen seed648 (8x32): raw weighted SD512.281, joint weighted SD84.5469, 36.71x variance gain (9.18x cost-normalized); grid difference 151.699 ->11.4461. The weight normalizer differs between auxiliary masses, so these unnormalized SDs must not be compared directly. Means remain unresolved; joint symmetry remains effective but no proof of better observed coefficient.
