# Finite-cutoff second-order weak stationary method and physical-lag bias checks

No change of physical model, source h_ext=0, cameras or sealed confirmation. Numerical timestep denoted h. r'=-1.25, 257 modes.

## 1. Why high precision requires continuum control

Repaired first-order implicit numerical kernels, frozen lag .008, independent paired panels using exact shared OU innovations:
- seed581 n20 h=.008→.004, B weighted stationary OU+orbit reward 1.21632964e-5→1.43965005e-5, paired change +2.23320413e-6 ±1.58577e-7 empirical SE (14.1 nominal SE).
- seed584 n16 h=.004→.002, same physical lag, B 1.36725220e-5→1.49537120e-5, paired change +1.28119005e-6 ±1.16560e-7 (11.0 nominal SE).
- Ratio of paired mean increments .574, consistent with order-one discretization but not itself a proof. Marginal A signals remain uncertain. Never treat a coarse numerical witness as a physically certified one. Both panels include proper row-local lag corrections and preserve all data. A numerical continuum bias of order ~10–20% in B materially exceeds target scale precision.

Additional independent polynomial stationarity-control trial: for any OU eigenpolynomial KH=a_H H, E_μh[H(Y)-H(U)-(1-a_H)H(X)]=0 under actual numerical stationarity. Apply full lag correction to control, not only base. 23 generic Wick features, train40/held32, freeze ridge weights. Held variance multipliers [0.837,1.937,1.071,1.457,1.616] across Ares, Aab, Aac, Abc, B: modest mixed improvement, Ares worse. B mean 1.16807e-5 ±6.68206e-7 after control; Ares .449e-6 ±.314e-6, Aab1.465e-6 ±.733e-6, other A small/uncertain. Do not use naive train-selected extra controls across levels.

## 2. Linearly exact trapezoidal step

Split actual B(x)=−Qx+D(x), Q positive diagonal real Fourier matrix. Set a=e^-Qh, β=(I-a)/Q, c²=(I-a²)/Q. The proposed step is
    Y = a X + c Z + (β/2)[D(X)+D(Y)],  Z standard real Fourier Gaussian.
Implicit map F_h(x)=x−βD(x)/2 is globally invertible, since after multiply by 2/β its Jacobian has symmetric lower bound min(2/β−Q)−a_exp>0 (global one-sided expansion a_exp=1.25). Coercive strongly monotone map has full range. Deterministic row-local residual solver retained. Maximal coupling acts on Gaussian preimage mean aX+βD(X)/2, *not* aX; OU reward references still aX+cZ. On accept of a maximal proposal, the reflected partner innovation is z2=z+d, then preimages agree. Initial implementation neglected z+d for the reference reward on successful meet; stopped seed587 before completion and fixed it, new independent seed588 underway. No historical result accepted from bug.

### Exact transformed Lyapunov identity (nonconvex case)

Let v=c^-1 F_h(X), w=c^-1[aX+βD(X)/2]. Since w = v + c^-1 β B(X), c^-2 β=(I+a)^-1 and 2I−βQ=I+a,
    ||w||²−||v||² = <X,B(X)>.
With exact solve v(Y)=w+Z, hence conditional E(||v(Y)||²−||v(X)||²)=N+<X,B(X)>. This is an exact identity despite explicit old nonlinear drift in trapezoid. Actual radial dissipativity <X,B(X)>≤a_exp||X||²−c_rad||X||⁴−.5<X,KX>, c_rad>0. At fixed h, ||v(X)||=O(1+||X||³), and F_h strongly monotone implies coercivity. Thus for large ||v||, deterministic mean radius ||w|| ≤ ||v||−c_h ||v||^(1/3). Gaussian norm has exponential moments; exp(s||v||) then satisfies geometric Foster drift outside compact. Approximate deterministic solve adds bounded preimage residual, preserves the conclusion. Gaussian preimage compact minorization and 10% maximal pair attempts imply unique numerical invariant and finite exponential fixed-h meeting tail. Numeric exact-identity QA seed586 n32: max residual2.27e−13, row-single equality, max solve residual5.11e−7. No use of numerical QA as proof.

### Uniform polynomial moments as h→0

Use W=h||v||², and exact mean preimage W_d=h||w||²=W+h<X,B>. For h in a sufficiently small fixed interval, W comparable below to ||X||² by uniform strong monotonicity of F_h and h c^-2 bounded above/below; W≤C(1+||X||^6) above. For p≥1, Gaussian noise √h Z gives
    E W(Y)^p ≤ W_d^p+C_p h(1+W_d^(p−1)).
For large X, W_d≤W and W_d^p−W^p≤−h c||X||⁴ W^(p−1). On compact, error O(h). Approximate solve residual O(h³) in F_h adds O(h³)(1+W^(p−1/2)); since W^1/2≤C(1+||X||³), absorb into negative quartic outside a fixed ball uniformly in small h. Integrate under invariant (finite all moments by fixed-h Foster), choose radius to absorb C_p h W^(p−1) by quartic. Uniform stationary E W^(p−1), hence all polynomial X moments. This proof uses actual radial bound, works at negative bare mass.

## 3. Actual local weak order two and stationary rate

At fixed x, smooth polynomial drift and ε=√h, implicit equation is smooth for small ε and all finite Gaussian z; inverse Jacobian uniformly bounded by diagonal β scaling and global one-sided bound. Differentiating gives polynomial-growth bounds in x,z for derivatives through required finite order; Y itself has polynomial growth via monotone inverse. Since distribution z symmetric and dependence h=ε², c=ε times smooth even factor, expected transition Taylor is even in ε. Terms through ε⁴ and bounded remainder ε⁶ provide O(h³) polynomially weighted remainder for test f with smooth polynomial-growth derivatives. Approx residual O(h³) preserves order.

The moment expansion δ=Y−x gives:
    E δ=h B + h²(DB B+ΔB)/2+O(h³),
    E δδᵀ=2h I + h²(DB+DBᵀ+B Bᵀ)+O(h³),
    E δ⊗3=2h² sym(B⊗I) [sum of 3 placements] +O(h³),
    E δ⊗4=4h² [sum of 3 Gaussian pairings]+O(h³).
Consequently P_h f=f+h L f+h² L² f/2+O(h³) for L=B·∇+Δ. Independent scalar quartic drift Gauss-Hermite test shows trapezoid local remainder order3 versus original fully implicit local order2; not used as proof.

For smooth polynomial-growth f, exact invariant μ exists and reflected W1 bound from earlier proof gives exponential convergence. Interpolating W1 coupled distance with dissipativity moments extends this to polynomial-growth Lipschitz f with slower rate and polynomially growing prefactor in x. Poisson solution u=−∫₀∞(P_t f−μf)dt has polynomial growth, Lu=f−μf. Uniform ellipticity and local interior regularity give smooth derivatives with polynomial growth: rescale ball about x to radius (1+||x||)^−3, ensuring scaled cubic drift and derivatives bounded, apply interior elliptic estimates and unscale. (Only finite derivatives needed.) Thus stationary identity for numerical ν_h gives
    0=ν_h Lu+(h/2)ν_h L²u+O(h²).
Apply same expansion to Lu: ν_h L²u=O(h), by uniform moments. Therefore |ν_h f−μf|=O(h²) at fixed physical model/cutoff. The same order holds for polynomial two-time witness at fixed lag T with integer T/h: finite-time weak telescoping and stationary expectation of gP_T f, derivatives polynomial by finite-time flow moment and one-sided Lipschitz. This proves second-order *rate*, not a priced constant. It does not justify an unbounded h→0 extrapolation CI or a KL certificate. Absolute C_f must still be bounded or addressed by reliable numerical interval / probabilistic design.

## 4. Actual local curvature diagnostic

For difference h=Y−X and midpoint m, exact symmetric potential
    w_m=(u'/2)m²−g' K m,
    <h,B(Y)−B(X)>=−<h,(K+r'+Π w_m Π)h>−u'/24 ∫h⁴.
At a single field x, curvature matrix Q_x=K+r'+Πw_xΠ. Split constant mode and high modes. A=r'+ŵ0, D_k=K_k+r'+min_grid(w) for k≠0. Grid quadrature is exact for h²w (degree≤4R, grid size>4R), so min_grid is legitimate quadratic-form lower, not an approximate spatial pointwise minimum. Schur sufficient condition for curvature ≥λ: λ<min D_k and A−λ≥Σ_{k≠0}|ŵ_k|²/(D_k−λ). This is a state-dependent exact-form lower bound, combining with global −1.25. Numerical evaluation seed585 n16 finite burn at 1120 states: lower bound mean2.55063, median2.45054, min .85695, 100% positive. Much faster typical local contraction than worst-case .06 reflection rate; not a uniform bound, not a certified stationary law, not Feynman–Kac contraction. A future rigour route needs quantitative occupancy/tail/averaged contraction, not extrapolation from observed positive samples.

## 5. Fresh independently paired second-order numerical pilot

Corrected seed588 n16, h=.008/.004, same physical lag .008; all pairs met. B OU+orbit controlled means 1.5273690664e-5 and 1.4817799464e-5, paired difference −4.5589120e-7 ±1.9741622e-7 empirical SE. Magnitude about 4.9× smaller than the first-order kernel h=.008/.004 change (+2.2332041e-6). Fine first-order h=.002 mean1.4953712e-5 (independent panel) is compatible with these marginal errors. This supports the utility of second-order method but does not provide a strict continuum error bound. A remains unresolved at this precision. The sign of the smaller paired difference need not match first-order, nor is it an extrapolation failure. Next use paired trapezoid .004/.002 and identical physical frames; actual KL error still wider than needed.
