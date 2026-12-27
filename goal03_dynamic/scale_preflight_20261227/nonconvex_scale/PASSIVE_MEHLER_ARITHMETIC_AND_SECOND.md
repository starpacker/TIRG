# Outward fieldwise Hodge computation and centered second potential

Same original R3 passive physical law, no external source. This continues PASSIVE_MATRIX_FREE_HODGE.md. No certified Gibbs expectation, camera coefficient, finite-g KL or scale claim.

## 1. Rational Gauss-Jacobi certificate

For auxiliary rational mass m=7/2, the exact first correction integral reduces to p=3,5 weighted power integrals on [0,1] with measure u^(p m/9−1)du/9. Orthogonal shifted Jacobi polynomials
    P_k(u)=∑_(j=0)^k binom(k,j) binom(k+β,k−j) (u−1)^(k−j)u^j, β=p m/9−1
have rational coefficients. The certificate independently verifies every exact inner product through k=n from raw rational power moments 1/(p m+9j); squared norms are 1/(p m+18k). Degree n roots are isolated by disjoint rational brackets with opposite signs and total n intervals in (0,1), proving all roots included. Positive Christoffel weight
    w_i = [∑_(k=0)^(n−1) (p m+18k) P_k(u_i)^2]^−1
is interval evaluated in rational Horner arithmetic. Root enclosure width ≤1e−65, weights ≤1e−45. Exact moments through degree 2n−1 enclosed; all 28/46 checked for p3/p5 rules. This is mathematically certified, independent of SciPy node values except their use as initial brackets. No generic time integration error. Audit certify_mehler_jacobi_nodes.py/json.

## 2. Fieldwise binary64 outward residual enclosure

The former FFT route was a floating point diagnostic. New independent direct Fourier convolution program evaluates R1=−F1 C on explicit exact dyadic Hermitian states, not claiming these rounded states themselves are exact Gibbs draws. It propagates coordinatewise absolute complex l1 balls for every operation. Midpoints complex binary64; error radius contains input balls plus standard IEEE unit-rounding bounds (4u for complex addition norm, 8u for complex multiplication), summation bound 4nu for at most 20,000 entries, rounded nonnegative bounds inflated by 1+2^−30 and nextafter (sufficient for the bounded number of operations), absolute underflow cushion 1e−300. All intermediates checked finite. Rational coefficients and Jacobi interval endpoints enclosed upon conversion to binary64. Direct untruncated intermediate convolution is used before final Fourier projection for cubics; no FFT roundoff assumption. Matrix-free skew adjoint and derivative calculated in the same balls; exact dyadic inputs denominated 2^20. The final norm interval includes radius l2 and binary rounding. This is an arithmetic/fieldwise certificate conditional on standard floating arithmetic, not a sampling confidence bound on the random field expectation.

Four independent sample-derived quantized fields (seed622), certified residual norm enclosures:
- [.08166649636011131,.08166649636696843]
- [.06621984979173410,.06621984979811206]
- [.06273515998913669,.06273515999567729]
- [.07557678743382110,.07557678743721905]

Largest individual vector norm enclosure radius 3.43e−12; independent FFT midpoint agreement within 9.20e−17. Exact rational input state arrays, root/weight proof, and source published. Arithmetic errors no longer prevent fieldwise first residual computation. The much harder remaining step is certifying the **Gibbs moments** of this residual and price of second response. Do not use four chosen values as a moment bound or imply the original scale slope follows.

## 3. Second potential fit on smaller centered vector

The exact identity in earlier report gives `R_ell=−(F0+F1)∇hbar_c+hbar_c R1`, whose gradient projection approximates L ell_c=a·∇h_c. The first-order residual must still be included. Here hbar=h0+h1, c=41.2 mathematical hidden-coordinate gauge, same underlying physical source. Actual independent original passive Gibbs training384/held384, seed621. The raw trial current hbar_c abar RMS436.161, skew-reduced R_ell RMS83.171, a ~51.807, first vector residual .11555. Four fits, all evaluated on identical held fields:
- direct scalar Poisson fit residual vector53.061, scalar319.082;
- direct current gradient projection residual vector146.231 and scalar933.599 (negative; noisy large solenoidal current);
- reduced current gradient projection residual vector47.545, scalar295.268;
- reduced gradient+exact skew-divergence trial residual vector33.169, scalar258.902.

This reduces the applicable vector residual relative to previous approximate second potential, but still much too large for camera goals. Direct projection of undiscounted current fails and is not to be scaled. Program passive_second_hodge_trial.py/json. The first run encountered an imported fit-name collision, corrected before the independently replayable final run; no result was taken from failed run.

## 4. Second leading-vector exact Gaussian Hodge

Rather than enlarge an unregularized fit, extract leading second vector Rlead=−F0 G0 where G0=∇(h0+c B00) is a quadratic gradient polynomial plus uniform constant. For each zero-sum triad, G0 quadratic coefficient g_ijk=p_ijk−c/2, symmetric; constant uniform l−c, l=−div F0 at zero. Under Mehler with Y=E_t X, covariance v,
    E[F0(X) G0(X)] = F0(Y)[G0(Y)+α_t e0]+β_t Y
where α_t=∑_j g_(0,j,−j) v_j and (β_t)_(−i)=2∑_(j+k=-i) f_ij g_ijk v_k. Follows directly from Gaussian integration by parts on linear F0, quadratic G0. For W2=−∫ E_t A_t dt, let ell2=δγ W2 and F2=DW2^*−DW2. Exact Gaussian Hodge gives
    Rlead=∇ell2+δγ F2;
    R_ell=∇ell2+δμ F2+[R_ell−Rlead−F2 C].
Thus compute the exact leading correction without mixing active law or fitting camera targets. Differentiated integrand separates z² P2(u)+z⁴ P4(u), degrees at most 18,36, so 10/19 Gauss-Jacobi nodes integrate exactly in exact arithmetic. Scalar/gradient trace can be evaluated by the same structure: tr(E² DA)=c0 G_t,0+2∑_k T_k |Y_k|²+∑_i e_i² β_i, T_k=∑_(i+j=-k) e_i² f_ij g_ijk; quadratic part only for p4. Gradient is c0 DG_t[e0]+4T Y. For p2 conditional G constant, only c0 term and β trace remain. Implementation passive_second_mehler.py; the covariance split and derivatives are explicit, not learned.

Actual original passive seed623, 192 independent Gibbs fields, same mass reference/gauge, held R_ell RMS82.945, leading vector81.717, omitted residual4.527, exact leading corrected residual5.684 (14.59× RMS improvement over R_ell, or ~5.8× compared to independently tested prior fitted residual33.169; different sample sets, so not paired claim). F2C RMS3.298, ell2 gradient RMS70.070. Finite directional scalar-gradient audit absolute 3.80e−7, adding three quadrature nodes agrees within 8.60e−14. This is still an empirical residual and first h error is separate. Complete 123-dimensional independent trace audit and rational node certificate provided in accompanying files.

Exact rational second Gauss-Jacobi rules p2/n10, p4/n19 certified through degrees 19/37, weight width 1e−45, root width 1e−65, all moment enclosure widths≤1.9e−44. Complete directional trace replay two physical sample fields agrees within 1.43e−11. This proves structure and numerical quadrature nodes, not the expectation of the second residual.

## 5. Frozen compact residual fit after exact leading correction

Independent seed624 actual passive Gibbs train256/held256. Base second vector residual RMS5.61529; fit small even gradient features (with no changes to hbar), and optional exact weighted skew multiplier controls. Held gradient-only RMS3.55584, gradient+skew with stricter relative eigencut 1e−6 RMS3.51230, looser cut1e−8 RMS3.52493. L4 gradient-only 4.850 vs joint5.069 (suggest retaining simpler gradient version for tail pricing; tiny extra RMS gain does not justify complexity). A separate actual first h approximation error remains in the physical source, so these are not error bars on actual second score. Preserve the exact leading potential and correction coefficients for subsequent explicit score tests. Full code/data in passive_second_residual_fit.py/json. No finite-drive correction and no cross-scale conclusion.

Next operation should target a fixed physical camera witness rather than more broad residual fitting: with time-odd witness φ, passive u(x)=E[φ(C)|X0=x], ψ=(−L)^−1 u, one has E[(ell0−ellT)φ]=2 E[ell u]=2 E[h a·∇ψ] (stationary reversibility, divergence free a). This exact identity eliminates the second potential from a targeted lower-bound witness, but ψ and the first h error must still be priced. Explicit ell2+gradient correction also permits independent reframed passive-film diagnostic with exact conditional null controls. Use a fixed observed witness and independent paths and paired time step; do not confuse diagnostic variance with a physical coefficient. Never use fieldwise arithmetic cert as a probability/expectation certificate.
