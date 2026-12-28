# R3 actual local affine conditional Gaussian bridge：数学 preflight，原五帧不改

**范围**：独立校准实际 R3 continuous drift b, 原 A 六实读出及 Gaussian detector、五帧 gap=.004,T=.016。仅两个预定的旧静态 anchors：R3 两原批准根的 fine 第0记录第0 chain（逐原 SHA核验），一个原 Hartree seed Sobol 数学节点（first of8）和同 node reversal。无真实动态轨迹、无新增物理样本、无确认集。第二独立比较仅数学 pre-time=.04（actual stationarity identity；原五帧间隔与读头不变）。这不是 actual path law proof 或 Gate D PASS。

## 1. 真 local affine Gaussian reference、Taylor defect
固定初态 x∈R^123，reference drift b_ref^x(z)=b(x)+Db(x)(z−x)。实际 field b=−(K+r)X−u/6 Pφ³+g P|∇φ|²+He0。exact defect with w=z−x:
 δb=−u/2 P(xfield w²)−u/6 P(w³)+g P|∇w|².
Linear/mass/H cancel exactly. Real Fourier orthonormal basis of 123 degrees，complex modes represented with sqrt2 normalization；actual detector C rows corresponding original Re/Im X/S. Grid19³ (>6R) 给 exact integration for pointwise polynomials appearing in energy cap. Code checks BᵀB/grid=I，actual b(x) vs existing physical FFT drift，exact Taylor defect numerical identity for predetermined small vector；full hidden convolution retained, no sampled trajectory. Local symmetric Jacobian maxima both anchors negative (~−2.658,−2.829), though affine reference would remain nonexplosive even unstable finite horizon.

For fixed x, write J=Db(x), affine mean m_t=x+∫0^t exp(Js)b(x)ds, covariance Σ_t=2∫0^t e^{Js}e^{Jᵀs}ds. Use augmented matrix exp / Van Loan block:
 Cov(Z_t,Z_s)=e^{J(t−s)}Σ_s for t≥s.
Full 30×30 movie covariance Q_Y with noise Γ blocks, conditional at arbitrary quadrature time μ_t|y=m_t+K_t Q_Y^-1(y−meanY), C_t|y=Σ_t−K_t Q_Y^-1 K_tᵀ. All hidden covariance generally non-diagonal and retained. No diagonal assumption. Conditional future likelihood h_t from affine transition to remaining actual frame times; future stacked operator A_f, covariance Q_f, shift c_f gives mean score grad log h evaluated at conditional mean
 Gbar=A_fᵀ Q_f^-1(y_f−A_f μ−c_f)
 and linear score derivative −A_fᵀQ_f^-1 A_f.

Global comparison uses original Hartree affine field J=−diag(K+m), center μ0 zero-mode (m=3.319500863746804, μ0=−.7322353763497583 from actual R3 r,H). Original source math node seed202612290104; all references same y and its reversal. Local/global no-pre both multiply EXACT SAME p(y0|x)=Gaussian(y0−Cx,Γ), hence improving future reference cannot remove first-frame sparse initial integration. This is algebra, not empirical assertion.

## 2. True conditional Jensen form and Wick cap with full non-diagonal covariance
Fixed x and y Gaussian reference bridge, localized Girsanov (both actual and affine nonexplosive), future score conditioning:
 p_true(y|x)≥p0(y|x)exp(Jensen),
 Jensen=∫[E δb·∇log h_t−E||δb||²/4]dt.
Conditional Gaussian polynomial integrability finite; detector noise positive. This is genuine conditional lower using mathematical reference, not a path acquisition.

For local reference defect write pointwise F=g A+q X²+p X³, X=w(field), A=|∇w|², q=−u xfield/2,p=−u/6. Global analog F=gA+(H−m μ0)+(m−r)X−u X³/6 (X full field). Exact δb=P_R F. For each spatial point conditional X and 3 gradient components joint Gaussian from FULL 123 covariance. Mean and local cov computed via orthonormal grid rows B,D. Projection contraction gives exact algebraic cap
 ||Eδb||²≤E||δb||²≤∫E F².
In cap all mixed terms retained (no triangle inflation). Gaussian formulas:
 E A²=(||ν||²+tr G)²+2tr G²+4νᵀGν;
 E[X^k A]=E[X^k] E A +2k (ν·c) E[X^(k−1)] +k(k−1)||c||² E[X^(k−2)],
 c=Cov(X,∇X), with μ/variance usual Gaussian scalar moments up to6. Therefore E F² exact polynomial in conditional means/local covariance. Grid19³ integrates it algebraically exact (Fourier support max6R); numerical FFT/grid/double matrix arithmetic NOT directed, so numerical integral remains nominal.

Mixed score exact Wick/Stein:
 E δb·∇log h = (Eδb)·Gbar−Tr[Q_f^-1 A_f E(Dδb) C_t|y A_fᵀ].
 E derivative Dδb[h] = P_R[2g E∇w·∇h−u xfield E w h−(u/2)Ew² h] local; global adds linear m−r and omits xfield term. Apply only on columns C_t|y A_fᵀ (rank≤24 after initial frame), no massive tensor. Lower J cap from mixed minus unprojected energy cap/4. All numeric time quadrature nominal; order2 per .004 gap and pre order4, predeclared first anchor forward order4 per gap/pre8 check; no directed matrix exponential or time remainder proof in this preflight.

## 3. No-pre diagnostic: defect small, initial sparsity catastrophic
Fixed node and its reversal (F/R). Initial log p(y0|x) forward −358.9196/−584.8024, reverse−788.2203/−686.5267, exact same local/global conditional factor. Therefore density for these two anchors extremely unrepresentative even though defect price modest.

R3 root1 local ∫E||δb||²/4 cap F/R .0440629/.0417736; global .0460987/.0458363.
root2 local .0672766/.0684945; global .0545288/.0555962.
Mixed local +.0604126/−.0025430, +.0538162/+.0284521; global−.0132149/−.0000770,−.0803563/−.0916200.
Nominal J cap local +.0163497/−.0443166,−.0134604/−.0400424; global −.0593135/−.0459132,−.1348851/−.1472162.
Combined log p0+J lower local −384.08606/−828.16395,−639.49031/−731.22275; global −384.08892/−828.16886,−639.47938/−731.21456. Gains from mixed score almost exactly cancel local p0 offsets; no major improvement. 2 vs4 quadrature first anchor forward J cap differences local≈5.33e−6/global≈4.14e−6, not rigorous quadrature remainder.
No-pre local defect cap not consistently lower than Hartree even before initial factor. Cannot use these sparse x anchors as actual invariant expectation.

## 4. Mathematical pre-time=.04 on same anchors/node
By true stationarity p(y)=Eρ[T_b(.04) F_y(X)], allows propagation before first measured frame in mathematical conditional representation; actual five frames / original gaps/.004 remain unchanged. Test constant local Jacobian at initial x over .056 total, not a new physical path. Initial log p(y0|x) much improved for both refs:
local F/R root1 −6.0442/−7.2243, root2−8.6534/−8.6379;
global −6.0197/−7.0757,−8.4587/−8.4075.
Conditional energy comparison, nominal same quadrature:
root1 local energy **lower** (projected mean norm) .2063445/.2099653 and cap .4128385/.4176858; global cap .1798227/.1774795.
root2 local lower .3618174/.3604262 and cap .6094051/.6060658; global cap .1942697/.1902394.
In all four comparisons even local lower exceeds global upper cap (algebraic pointwise bounds, at nominal weighted time nodes). Sharper projected local Wick tensor cannot reverse this energy disadvantage at those nodes.
Mixed local +.1074014/+.0392232,+.2189285/+.1923472; global+.0057265/+.0027228,−.0585705/−.0452793.
Nominal J cap local−.3054371/−.3784627,−.3904767/−.4137186; global−.1740962/−.1747567,−.2528402/−.2355187.
Combined log p0+J local−11.93206/−12.39686,−14.74268/−13.97683; global−11.70629/−12.16246,−14.32236/−13.55337. Thus const local pre-time lower is worse by .226/.234/.420/.423 logarithmic units than global Hartree. 2 vs4 pre-time first anchor forward J difference local≈3.94e−5/global≈3.10e−6; numerical not certified.

Interpretation: mathematical pre-time mitigates initial likelihood sparsity dramatically for these fixed anchors; constant local tangent reference does not improve joint conditional denominator relative to prior global Hartree. Finite horizon conditional covariance contains substantial thermal fluctuations and anchor-relative displacements, so exact zero linear defect at initial radius is not same as minimizing bridge residual energy. A time-dependent affine statistical linearization E(Db[Z_t]|y,x) with corresponding conditional mean may be better (Gaussian least-squares linear drift and mean, nonlinear covariance self-consistency), but it was NOT executed; no reason to expand node menu after this negative constant-reference result.

## 5. Scope and stop
This is a conditional feasibility preflight (full 123 state, no genuine dynamic physical data). Analytic conditional formulas, projection cap and first-frame invariance are rigorous. Matrix exponentials, Gaussian root solve, quadrature, and numerical comparisons are nominal; true stationary density integration, compact-core uniform lower, conditional likelihood sign upper/numerator, original five-frame full KL bounds and scale dominance are NOT paid. Both mathematical experiments retain forward/reverse and all fixed anchors. Initial startup script type-conversion error occurred before any anchor evaluation; fixed deterministically. No physical acquisition. Gate D NOT PASS.
