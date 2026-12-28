# 真实 R3 FieldStrang finite-step weak bias：局部 order2 + actual contraction + uniform numerical moments
承接已独立验证的真实连续 R3 global contraction 与 actual discrete Lyapunov（同一 independent calibration physical model）。无新增 physical samples，也不擅自把连续 contraction 当作离散同样性质。令 δ 为 numerical substep，原观测 lag h=.004 不变。此页建立 stationarity/finite movie weak-error 的明确理论路线，数值 constants 未支付。

## 1. Actual numerical invariant uniqueness（不是同步收缩）
对 fixed δ，真实 FieldStrang kernel：continuous input mean V(x)（pre-active midpoint + passive affine/cubic），nondegenerate Gaussian preimage ζ，随后 deterministic measurable implicit solver (包括 residual stopping) 和最后 active half step。任意 x 的 preimage Gaussian 与任意固定 Gaussian measure mutually absolutely continuous；共同的 deterministic map pushforward 后 Q_δ(x,·) 与一个共同的 Lebesgue-image probability λ_δ 等价，且依赖 x TV-continuously. Actual numerical invariant existence 由 uniform Lyapunov 和 Feller 得到。若有两个不同 invariant，signed difference 的正/负 Jordan measures 均 nonzero，同一 kernel 推进后与共同 λ_δ 等价，strict overlap 导致 TV norm 严格下降，矛盾。因此 **unique numerical invariant π_δ**，即使 pathwise numerical global contraction 失败。True polynomial moments (all fixed integer orders) 由 Lyapunov existence construction 得到，uniform h small with proper solver tolerance.

## 2. Local weak order2 与 solver tolerance
Actual passive step exact root Y satisfies U_δ(Y)=a x+βD(x)+ζ. Taylor in signed ε=√δ with ζ=ε C_ε N (analytic even-in-ε matrix C_ε), derivative of implicit root uniformly invertible in β metric (D′ upper finite; cubic Hess PSD). True polynomial D derivatives, uniform root growth give polynomial bounds in x,N for up to 6 ε derivatives locally δ≤δ0. Gaussian symmetry cancels odd ε powers in expectation. Direct drift/increment moments through ε⁴ match true passive additive noise generator; symmetric active midpoint two halves, tamer differs from actual active at O(δ²) ⇒ local weak
 Q_δ φ=φ+δ Lφ+δ² L²φ/2+O_φ(δ³)
 for smooth polynomial-growth derivatives through necessary order. True Dynkin expansion same. Approx root error C tolerance ⇒ weak add Cφ polynomial·tolerance, normally O(δ⁴), with numerical floor1e−12 distinct (for paired .001/.0005 treat as fixed finite fee, do not claim asymptotic tolerance scaling). No exact third order: scalar linear test has explicit nonzero δ³ discrepancy.

The rigorous local estimate to price is
 |(Q_δ−P_δ)φ(x)|≤ C_{R,k}(δ³+tol_δ)(1+||x||^m)× weighted C^6 norm φ,
 with finite constants from the above implicit/true generator expansion. Exact practical constants still not computed for frozen detector gate.

## 3. True higher derivative semigroup decay, actual continuous model
Real drift sym Db≤−rI globally so stochastic flow J=D_xΦ_t has norm≤e^(−rt) pathwise (additive noise). D²Φ_t satisfies variation integral
 D²Φ_t=∫₀ᵗ J_(t,s) D²b(X_s)[J_s,J_s]ds,
 with true D²b=O(1+||X||), D³b constant, D^k b=0 k>3. From coupling to true invariant X*_s,
 ||X_s^x−X*_s||≤e^(−rs)||x−X*_0||, giving uniform polynomial moments E||X_s^x||^p≤C_p(1+||x||^p). Minkowski in derivative variation yields E||D²Φ_t||^p≤C_p(1+||x||)^p e^(−rpt); induct higher derivatives through degree6, every forcing term has at least two lower derivative factors and the propagator e^(−r(t−s)), so integrable e^(−rs) with polynomial-in-x moments. Thus for bounded smooth Gaussian-detector-convolved test (derivatives bounded by Gaussian Hermite moments) nonzero derivative orders 1..6 of P_t φ decay ≤Cφ,R polynomial(x)e^(−rt). Centered test value similarly via actual contraction to true stationarity. For general smooth polynomial-growth φ same proof with stationary moments.

## 4. Stationary telescoping and original finite movie
For exact numerical πδ and smooth φ, true P_t:
 Eπδ φ−Eρ φ = Σ_(k≥0) Eπδ[(Qδ−Pδ)P_(kδ)φ].
Telescope finite sum (πδ invariant), P_t φ→Eρ φ by actual contraction, use uniform numerical moments. The local weak bound and true derivative exponential decay give
 **|Eπδ φ−Eρ φ|≤C_R,φ (δ³+tolδ)/(1−e^(−rδ))**,
 with formal O(δ²) if tol≤O(δ³), including exact root/tol O(δ⁴). Constants not uniform R nor necessarily small. For a finite burn nδ from any prescribed μ0, similar finite telescope plus actual continuous burn fee, using finite-time Lyapunov moment bounds.

Full five-frame detector test F bounded, convolve independent original Gaussian detector in all frames to smooth H(x0,...,x4), uniform derivatives via Hermite bounds. Original movie with h=mδ, telescope 4 gaps and initial distribution; future exact P_h applied to smooth multivariate test remains smooth in gate-relevant arguments by actual derivative bounds. Each gap uses local weak error × m, and initial stationary term uses above. Thus actual numerical stationary observed statistic vs real continuous target has weak O(δ²) theoretical structure (fixed h). This is not an actual certified numerical μnat fee until concrete constants and finite numerical-state/detector moment estimates are audited. Since signal tiny, conservative constants could still exceed it.

No new trajectories, no confirmed .004 signed lower or full noisy KL upper, no R4–6 extension. Gate D NOT PASS.
