# Whole stationary Gaussian driving noise: camera-fibre tangent projector

This extends the direct KL bridge, not a new actual KL estimate. No physical samples added.

## Stationary realization without unknown initial score
The original global contraction gives ||J_{t,s}||op ≤ exp(−(t−s)) for true drift tangent flow. Dissipative polynomial drift gives stationary finite moments. On two-sided Brownian noise W, construct stationary X_t as pullback limit of solutions started at 0 at −S, using synchronous contraction and uniform second moments. It converges in L² (and along integer starts almost surely by summable contraction), and its law is the unique original μ. Thus the original forward experiment is a function of Gaussian noise on (−∞,T], plus independent camera noise. No score of μ is needed to vary the old stationary field.

The derivative D_sX_t=√2 J_{t,s} for s≤t, zero otherwise. The infinite past is integrable by contraction. The second derivative is
    D_r D_s X_t = 2∫_{max(r,s)}^t J_{t,u} D²B(X_u)[J_{u,s},J_{u,r}]du.
Minkowski over the two past directions gives Hilbert-Schmidt bound by ∫_{−∞}^t e^{−(t−u)}||D²B(X_u)||HS du; finite all fixed moments since D²B is affine in the field. Smooth localized approximations justify these chain rules and pullback limits. For a bounded (smoothly clipped) modeled drift difference, its likelihood has all fixed moments on the finite movie; the known polynomial drift, bounded first cap derivative, tangent bounds and stochastic-integral differentiation give the required first Sobolev moments. Any implementation with a hard cap can use the Lipschitz Sobolev chain rule or a specified smooth cap and reprice its slight difference.

## Exact finite-camera projector
Let H be the Gaussian Cameron-Martin space of driving noise and the standardized independent camera noise, C the original five noisy frames (30 real coordinates), A=D C:H→R^30. Define M=A A^*, P_C=A^*M^-1 A. Because the camera noise block is exactly Σ_noise^(1/2),
    M ≽ Σ_noise ≻0.
For any v in R^30, its process contribution satisfies
    || Σ_j √2 J_{t_j,·}^* O^* v_j ||² ≤ 5 Σ_j |v_j|²,
by the individual integral ∫_{−∞}^{t_j}2 exp(−2(t_j−s))ds=1 and Cauchy over the five frames. Hence λ_max(M)≤5+max noise variance and the condition upper is 22358.83 for the original noise (use exact calibration endpoints in proof). If one truncates the tangent past before −S, missing Gram is positive, norm≤5 e^(−2S); this is a tangent error, not a dynamical burn-in certificate. There is no arbitrarily small camera conditional Jacobian denominator.

Let w=(Z_t θ_t,0) be the reference likelihood martingale integrand (past and camera component zero), so Z_T−1=δ(w). Set u=(I−P_C)w. Gaussian divergence (Skorohod, not generally an Itô integral) obeys E[δ(u)|C]=0, since A u=0 pointwise and Gaussian integration by parts pairs Dφ(C) with u. The original direct-KL residual becomes exactly
    Z_T−f(C)−δ(u)=1−f(C)+δ(P_C w).
This removes ALL tangent noise directions except a rank-30 range, including stationary past and actual camera noise. No conditional density evaluation or unknown stationary score in this null. It does not by itself bound the size of the remaining random divergence; P_C depends on the actual path, so its derivative terms must be retained. With h=M^-1 A w,
    δ(P_C w)=Σ_j h_j δ(D C_j)−<D h_j,D C_j>.
Bound/evaluate this expression under actual forward law, including all derivative and cap terms. Exact Skorohod second-moment identity for u supplies quadratic derivative cross terms; do not replace anticipative δ by an Itô integral.

## Simpler finite-coordinate fibre controls and completeness
At any finite smooth Gaussian-noise approximation let C=F(ξ)+Σ^(1/2)η, with η independent standardized multi-dimensional camera noise. For arbitrary smooth a(ξ,η), tangent vector V=(a e_i,−a Σ^(-1/2) ∂_iF) preserves C. Its exact finite negative Gaussian divergence is
    z_i = ξ_i a−∂_i a − η·Σ^(-1/2)∂_iF a + (Σ^(-1/2)∂_iF)·∇_η a.
E[z_i|C]=0 by direct Gaussian integration by parts. This avoids a Gram inversion if preferable. For positive smooth Gaussian density and F, each measurement fibre has global graph η=Σ^(-1/2)(c−F(ξ)), connected. In the corresponding conditional law in ξ the tangent divergence is the weighted integration-by-parts divergence. A square-integrable function orthogonal to all compactly supported smooth tangent divergences has weak gradient zero along almost every fibre, thus is a function of C alone. Consequently closure of such nulls is the conditional-null space. This is an existence/completeness result for finite-coordinate controls, not a quantitative convergence rate or permission to substitute a discretization error into the physical continuum certificate.

Independent rational nonlinear example C=x+(y²−1)/5+η/3, Z=1+(x²−1)/10+(y²−1)/5 demonstrates that generic tangent-null polynomial regression needs no target conditional likelihood. Positive observable f is a normalized quadratic with minimum 164521/184420. Exact Gaussian residual without null .07608475; degree-4 null controls (60 independent controls) reduce residual to .004740854 (93.77% reduction); certified residual price via f minimum .00531427. All nulls agree exactly on tested moments. This is synthetic calibration, not a physical camera score. The remaining observable approximation f is the reason residual does not vanish.

A/B local linear physical Jacobian screen at the same 24 archived centered Gaussian fields confirms stable Jacobians by the prior contraction margin and finite-lag Gram condition ~147–178 (median ~168). These are frozen Jacobians, not the true nonstationary tangent Gram; the analytic noise floor is the rigorous conditioning statement. No trajectories used. Next build actual forward-only low-cost reference integration with tangent covariance and controls, and price its numerical approximation, rather than estimating two enormous independent camera likelihoods.
