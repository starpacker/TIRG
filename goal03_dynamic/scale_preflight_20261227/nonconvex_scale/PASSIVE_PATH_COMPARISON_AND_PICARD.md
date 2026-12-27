# True passive path comparison and residual-based Picard envelope

Original R3 passive continuous stationary path, fixed physical zero external field. This develops rigorous path-space moment tools; no weak camera witness sign, finite drive or scale verdict follows just from them.

## 1. Exact stationary passive likelihood vs stationary OU

Auxiliary Gaussian reference γ_m with q=m+K, H=(m−1)||X||²/2−∫F⁴/24, Z=Eγ e^H, actual μ=γ e^H/Z; C=∇H. Both diffusions nonexplosive, standard localized Girsanov and actual law mass imply for the whole continuous path on [0,T]
    R=dP_μ/dP_γ
     = Z^-1 exp[(H(X0)+H(XT))/2 +∫_0^T W(X_s)ds],
    W=−(1/2)Lγ H−(1/4)||∇H||².
Indeed initial ratio e^H(X0)/Z times stochastic exponential for gradient drift C; Itô dH converts the stochastic integral to endpoints and occupation. This exact identity does not assume OU equals physical passive dynamics. It avoids unknown trajectory score and stochastic integral when pricing passive path moments.

Use α=m−1, s=||X||², physical B0=−(I+K)X−ΠF³/6. Then
    W = −αN/2 + N s/4 + (||qX||²−||B0||²)/4
      ≤ −αN/2 +∑_i [N/4 + α(m+1+2K_i)/4]|X_i|² − s²/12 − s³/144.
Calculation: ΔH=αN−Ns/2. Expand B0 square; ∫(KF)F³=3∫F²|∇F|²≥0; ∫F⁴≥s²; ||ΠF³||²≥(∫F⁴)²/s≥s³. Drop nonnegative spatial gradient term. All statements finite-dimensional with physical Fourier projection; no unbounded reference potential claimed.

For arbitrary deterministic tangent parameters s_H,s_W≥0, use convexity:
    H ≤ a_H s+c_H, a_H=α/2−s_H/12, c_H=s_H²/24;
    W ≤ w0+c_W+∑ a_i |X_i|²,
    w0=−αN/2, c_W=s_W²/12+s_W³/72,
    a_i=N/4+α(m+1+2K_i)/4−s_W/6−s_W²/48.
Hence for p=2 or any p>1 whose Gaussian quadratic path integral is finite,
    Eγ R^p ≤ e^{p(c_H+T(w0+c_W)−log Z)} ∏ E_(OU q_i) exp[s_e(X0_i²+XT_i²)+b_i∫ X_i²],
    s_e=p a_H/2, b_i=p a_i.
Use Jensen log Z≥α V/2−V²/8, V=Σ1/q. The product is over independent orthonormal real Fourier coordinates, not complex duplicated independent modes.

## 2. Scalar Gaussian quadratic path integral and rational proof

For scalar stationary OU dX=−qXdt+√2 dW, use Feynman-Kac ansatz e^{A(t)x²+D(t)}, A'=4A²−2qA+b, D'=2A, A(0)=s_e. Let vector (x(t),y(t)) evolve under [[0,−4],[b,−2q]], initial (1,s_e); A=y/x, D=−log x/2. If x>0 for all t≤T and d=x(T)(1−2s_e/q)−2y(T)/q>0, then exact M=1/√d from integrating stationary Gaussian. Rigorously justify by stopped Feynman-Kac and Gaussian quadratic moment formula; the nonsingular Riccati solution gives finite quadratic mgf (one may verify the solution by the finite-time Gaussian partition or exponential martingale with finite linear drift kernel).

Exact rational Taylor of 2×2 vector exponential through degree99, norm remainder majorized by (||M||∞T)^100/100!/(1−||M||∞T/101). Certify x(t)>0 via exact coefficient interval polynomial on 64 subintervals covering [0,T], denominator strictly positive at T. Positive rational exp upper for prefactor and rational outward roots in product; no floating optimizer used as proof. For T=.016:
    m=1.5, ||R||₂≤27.19476602335
    m=1.75, ||R||₂≤28.761528577318
    m=2.974, ||R||₂≤97.217033092084.
This is a conservative **full path** density-moment bound, not an observed KL, not close enough by itself for a small conditional score. It enables mathematical transfer of any certified OU path L4 polynomial moment to true passive path L2 (factor sqrt(||R||₂)). Shorter intervals also certified separately (stationary full path ratios, not conditional on arbitrary initial x). No changes in physical mass: each m is an auxiliary Gaussian reference only. Floating optimization of shell-dependent OU comparison gives m-dependent δ_k but slight best p2 gain 27.19→26.98; not worth expanding, and higher-p runs started infeasible (negative method outcome).

## 3. Passive Picard envelope, no active data

Take common OU reference Y started at true passive X0=x, same Brownian as true physical X. Let Z(t)=∫_0^t e^(−q(t−s)) C(Y_s)ds and trial Xtilde=Y+Z. Its deterministic pathwise residual is r_s=C(Xtilde_s)−C(Y_s). Since physical passive drift is uniformly contractive with λ≥1, exact continuum error
    ||X_t−Xtilde_t|| ≤ E_t=∫_0^t e^(−λ(t−s)) ||r_s|| ds.
This does not use a Lipschitz bound on high-dimensional physical drift. It follows by norm differential inequality; Brownian noise cancels. For fixed detector-averaged Wick witness φ,
    |φ(X)−φ(Y)−Dφ(Y) Z|
      ≤ |φ(Xtilde)−φ(Y)−Dφ(Y)Z| + ∑_frames ||∇_j φ(Xtilde)|| E_j + higher(E).
Here higher(E) is a finite explicit polynomial: expand each quartic term around trial, sum absolute coefficients for ≥2 error factors using |error mode|≤E_t; similarly rank-two Wick subtraction terms. The rank-one variation uses full aggregated witness gradient (signed cancellations retained), not sum of term gradients. All true error is now bounded by polynomial OU-path trial quantities and deterministic envelope. For rigorous population application, sample bounds must be replaced by exact Gaussian/tail/quadrature moment certificates, and OU initial density μ compared to stationary γ. This is distinct from merely subtracting a numerical tangent and treating sample variance as a proof.

For auxiliary active first conditional tangent in centered coordinates, use true v satisfying v'=DB0(X)v+b_c(X), zero initial. Reference v0'=−qv0+b_c(Y), first mixed correction w'=−qw+DC(Y)v0+Db_c(Y)Z. The trial vtilde=v0+w residual from plugging into true tangent at Xtilde is
    r_v=[DC(Xtilde)−DC(Y)]v0+DC(Xtilde)w+b_c(Xtilde)−b_c(Y)−Db_c(Y)Z.
The real tangent error additionally has coefficients DB0(X)−DB0(Xtilde) and b_c(X)−b_c(Xtilde); bound these by E_t and polynomial trial fields, then contractive variation of constants. This provides a future deterministic conditional first-response correction, but the present implementation only tests passive Picard envelope. No actual active simulation or altered source.

For shorter **stationary** physical passive intervals using m=1.75 auxiliary comparison, rational certificates improve the L2 density upper to 4.874756045491 at T=.004, 3.40603907046 at .001, 3.214796920086 at .0005. These can be used for local interval Gaussian moment pricing, but not as conditional density bounds at each fixed state and not multiplied as if intervals independent.

First Picard numerical feasibility seed641, 256 actual passive Gibbs starts and OU-driven trial (no active or physical extra trajectory), h=.001. End norm envelope RMS8.936e−4, exact polynomial witness Taylor remainder RMS7.00e−8, aggregated gradient/error envelope1.850e−6, higher order envelope1.637e−7, total2.051e−6. Median4.279e−7: high-tail contribution significant. Diagnostic envelope about 5–6 times prior conditional-estimator RMS. Rigorous deterministic interval identity is real, but time quadrature and random-population moments unpriced. 

**Second Picard improvement:** Let Z2=∫ e^(−q(t−s))[C(Y+Z1)−C(Y)]ds, trial X2=Y+Z1+Z2. Its physical-state residual r_s=C(X2)−C(Y+Z1); same contractive formula bounds true X−X2. Keep original first conditional correction Dφ(Y)Z1, so remainder consists of explicit polynomial φ(X2)−φ(Y)−Dφ(Y)Z1 and error envelope. Same seed641/256 physical Gibbs starts/OU increments, h=.001:
- final state error envelope RMS4.417e−5 (vs8.936e−4 at first trial, 20.2× reduction);
- explicit polynomial remainder2.406e−7, gradient envelope8.99e−8, higher4.30e−10, total3.124e−7 (6.56× reduction). Median2.78e−8. 
This is comparable to earlier paired true-minus-OU tangent conditional diagnostic. Crucial improvement: remainder is now an ordinary explicit Gaussian-path polynomial plus small deterministic error envelope, no unknown actual passive path needed for pricing. The polynomial has higher degree; numerical population diagnostics are **not** outward integrals.

**Active first tangent of second Picard:** v0=∫E b_c(Y), V2=∫E[DC(X1)v0+b_c(X1)] with X1=Y+Z1; this is the derivative of the actual Picard trial with respect to g (not an extrapolated active path). V2 residual at X2:
    r_v=DC(X2)V2+b_c(X2)−DC(X1)v0−b_c(X1).
The true physical v−V2 satisfies contractive variation with forcing r_v+ [DB0(X)−DB0(X2)] V2 + b_c(X)−b_c(X2). With state error cap E, field sup controlled by sum |Fourier coefficients|,
    ||DB0(X)−DB0(X2)|| ≤ √N E||F2||∞ + .5 N E²;
    ||b_c(X)−b_c(X2)|| ≤ [2√Kmax Σ√K_i |X2_i|+c Σ|X2_i|]E
                            + [√(Kmax ΣK)+c√N/2] E².
Both are valid retained-real-coordinate operator bounds by Fourier convolution and Cauchy. Integrate forcing with contraction to get E_v. Then derivative-witness error: aggregated Dφ(X2)·(v−V2) bounded by ∑||∇_j φ|| E_v,j; plus exact product expansion for (Dφ(X)−Dφ(X2))v, using E and |V2|+E_v. This gives pathwise conditional difference bound for u_B^phys−u_B^OU by explicit polynomial Dφ(X2)V2−Dφ(Y)v0 plus errors. Exact continuum formulas, but presently sampled numerically.

Same seed641, actual passive Gibbs, OU only: E_v RMS.002216, explicit difference7.055e−6, tangent error4.027e−6, observer gradient error7.605e−7, total envelope1.124e−5. Median1.896e−6. This is near earlier directly coupled numerical physical derivative RMS5.56e−6 and not a huge generic drift estimate. It suggests a feasible rigorous route: bound Gaussian polynomial norms and deterministic time-integration error of these envelopes, then multiply by true first Hodge ε bound. No claim the empirical envelope RMS is itself a population upper. 
