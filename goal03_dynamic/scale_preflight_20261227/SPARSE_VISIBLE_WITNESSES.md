# Compress the original five-frame reference directional score into reusable two-frame witnesses
2026-12-27 Shanghai, development only. No change to physical observation, model, Gate D, or actual endpoints.

The repository already computed the leading OU-interpolation quartic score for A (86 terms, 5 momentum blocks, known leading KL coefficient between 1.67380404268264e-8 and 1.67380404268299e-8), with a single resonant adjacent witness capturing 54.6094% of that reference coefficient. This is an interpolation limit in the old model, not a prediction at physical drive.

Construct all stationarity-averaged, time-odd real Wick quartic functions from those exact momentum blocks. Greedy design on fixed reference covariance and exact previous score tensors. Preserve each candidate's stationarity averaging and reversal symmetry. In 1196 candidates: 4 adjacent-frame witnesses capture >83.4264685%, 6 adjacent >85.1896857%; 8 two-distinct-time witnesses >92.2446662%; 6 unrestricted >91.0666028%. Audit re-evaluated rounded fixed coefficients with exact fractions and existing Taylor/grid arithmetic and propagated input noise uncertainty. Audit gives achieved reference 2-sided variational lower coefficient E_ref[L T]−E_ref[T²]/2; it is not the true physical lower bound. No use of confirmation data.

The first four adjacent-frame terms (use a=(1,0,0), b=(1,1,0), c=(1,2,0)) are:
1. existing Re(X_a X_{−b}² at early time times X_c at later time minus reversal);
2. |X_b(0)|²|X_a(h)|²−reversal;
3. |X_c(0)|²|X_b(h)|²−reversal;
4. Re(|X_a(0)|² X_{−c}(0)X_c(h)−reversal).
Each is averaged over four adjacent frame pairs and coefficient signs follow the artifact. Wick subtractions are time-odd degree ≤2; their true expectation is zero by translation, spatial inversion and stationarity. Thus physical mean certification uses only the raw quartic means. Physical covariance still needs full Wick/noise pricing. This reduces target count, not the physical error budget.

## Pair-current time-zero source identity
For any two different visible Fourier powers A=|Y_a|² and B=|Y_b|², their comparison centered powers X=A−1/q_a and Y=B−1/q_b are OU eigenfunctions. Let actual drift correction D, and D acting on a function denote D⋅∇. Actual L0 terms of source S=A L B−B L A can be removed exactly using
R=−[(q_a−q_b)/(q_a+q_b)]XY−X/q_b+Y/q_a.
L0 R=S_0 (only the OU part). Since μ L R=0, actual stationary zero-lag source
μ S = 2/(q_a+q_b) μ[ q_a X (D⋅∇B) − q_b Y (D⋅∇A)].
No weak-drive assumption. Independently enumerate exact polynomial terms under Gaussian Wick expansion and group-average cubes, then transfer via existing 4th-order signed center and radius .345526. Initial source centers for (a,b), (b,c), (a,c) about 7.04e−6, 2.83e−6, 1.42e−6, with pessimistic uncertainty radii 1.398e−3, 3.182e−4, 5.645e−4. These intervals cross zero; the radius-only method fails. They are not certified signal values. Use full physical generator constraint to fit a new signed Poisson control, not more random samples. At exactly h=0, the Re(|X_a(0)|² X_{−c}(0)X_c(h)−reverse) derivative is half that of the pair-power current μ[A L C−C L A]: this follows by stationary antisymmetric generator 2v⋅∇, and Re( X̄_c v⋅∇X_c)=v⋅∇|X_c|²/2. This means its contact source is reused, but finite-time propagation and variance differ.

For OU eigenpolynomials f,g, define F=(L+α)f, G=(L+β)g and reverse F^-,G^-. Then (∂+α)(∂+β)(μ f P_t g−μ g P_t f)=μ F^-P_t G−μ G^-P_t F. The homogeneous initial derivative uses the above pair-current source; same K(t)=(e^−αt−e^−βt)/(β−α) as the old lag proof, K=t e^−αt for equal αβ. This is how to extend old certified adjacent resonant transfer to three pair directions, without inventing new observations.

## Negative screens and next work
Gaussian conditional attenuation of original five-frame noisy modes is weak even for reversal-odd degrees: max even squared singular .9980742, max odd .9851516; generic Hermite-degree cutoff needs thousands of degrees for small residual. Not a lower bound on all methods. Stationarity zero-mean control optimization for old A witness only lowers reference variance by .35%, insufficient. Therefore prioritize actual **sparse pair-current stationary source**: exact generator low-rank Poisson corrections and paired signs, then finite-time propagation, then a certified multi-witness mean/covariance lower. In parallel analytically pursue true conditional signed-residual upper. No actual KL tightening or Gate D pass from these reference diagnostics.
