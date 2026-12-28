# Actual R3 global synchronization、真实 stationary Poincare/LSI 以及 physical field sensitivity

范围：独立校准 actual R3 continuous Galerkin with binary r=1.4523611275675177,u=1,g=.02,H=−2.2997887474011196, N=123,原真实非线性、全 hidden modes。数学证明，不运行任何真实轨迹，不打开确认，不混原 MH。原 .004 fixed gap KL sign/upper和 Gate D 仍未支付。

## 1. 独立 exact SOS 核验及 global contraction
独立 verifier 以 basis [1,cos1,sin1,cos2,sin2,cos3,sin3] 的 complex Fourier Gaussian-rational coefficients直接卷积四因子积分，不调用 root coefficient generator，检查全784 grouped polynomial coeff. 两 root certificates：
- C1²=185/4，SHA58884582d00e76259d2435d9f7de62446d9894558badaed85f2ed77517e1497d，49 rational LDL pivots正，min6.2051398e−5。
- C1²=38，source SHA6849fd2d008dfcb97031ce2beedcd5cbcae8ccb57873492a6a4c36823698228f，49正，min5.5219132e−5；ROOT_BERNSTEIN38_VERIFY.json 完整 exact rational pivots。两者 coefficient equality exact。
因此对每个 univariate degree≤3 real w,x：
 ∫ w²|x'|² ≤38∫w²x².
Actual 3D 逐坐标固定其它坐标（仍 univariate trig degree≤3），physical gradient scale3，sum 三坐标 gives ||w∇x||²≤C||wx||², C=27×38=1026. No random extrapolation。

For actual real full drift, midpoint Jacobian energy
 〈w,Db(x)w〉=−K_w−r Z_w−u/2||xw||²−g∫w²Δx.
Integrate by parts, last ≤2|g| sqrt(K_w)||w∇x||≤2|g|sqrt(C K_w)||wx||.
Young fraction e∈(θ,1], θ=2g² C/u, leads
 〈w,Db(x)w〉≤−rZ_w−(1−θ/e)K_w−(1−e)u||xw||²/2.
θ actual exact binary ≈.8208<1. Taking e=1 gives κ=1−θ≈.1792; for field susceptibility e=.84 retains κ≈.02285714, γ=(1−e)/2=.08 for u||xw||².
Global Euclidean synchronous contraction rate r (and extra kinetic). This is actual all-midpoint/hidden modes, unlike finite fixtures. My independent exploratory deterministic separable trig fixtures all negative; exploratory alternate charge-block SOS searches stopped when root exact verified, not used as proof.

## 2. Actual invariant diffusion consequences, continuous burn quantitative
Γ_2(f)=||Hess f||²−∇fᵀ Db_sym ∇f≥r Γ(f)+κ∑K_k|∂_k f|². Semigroup gradient bound |∇P_t f|²≤e^(−2rt) P_t|∇f|² by synchronous derivative flow; true stationary Poincare from variance dissipation Varρ f=2∫0∞ Eρ|∇P_t f|². Hence true symmetric Dirichlet Aρ=−ρ^-1 divρ∇ gap≥r. No reversibility needed, no assertion ∇²logρ sign. Likewise positive f entropy dissipation and gradient/Markov Cauchy inequality |∇P_t f|²/P_t f≤e^(−2rt)P_t(|∇f|²/f) give LSI Entρ(g²)≤(2/r)Eρ|∇g|². True r lower1.4523611, LSI factor1.37706798. Localization/approximation using finite moments extends smooth tests. Numerical discrete kernel not automatically contractive.

Couple exact true continuous diffusions with common Brownian noise; ||X_t−Y_t||≤e^-rt||X0−Y0||. W2 burn to ρ. Actual original initial mix (equal ±1 zero-mode shift, independent Gaussian q=K+m) mean0, E||X0||²=1+Σ1/(K+m). From strict radial moments Eρ Z≤28.05677. Independent starting stationary draw gives W2_init mixture upper5.68688; individual chain via triangle7.36661.
Original five noisy camera movie |F|≤1. For any common-noise path pair, total absolute Gaussian shift density difference ≤sqrt(2/π)||Γ5^-1/2 (Z^+−Z^−)||; detector gain cancels under noise whitening; C norm and exponential path contraction at t_i yield Lipschitz in initial state≤117.94465 (strict rational formula, raw variance exact). Consequent expectation bias upper for exact continuous diffusion:
 t=6 mix W2≤.00093403, chain .00120991; |movie bias|≤.110164/.142703.
 t=8 .006033/.007815 (movie);
 t=10 .000330391/.000427978;
 t=12 1.80936e−5/2.34378e−5;
 t=14 9.90875e−7/1.28355e−6.
All exact rational outward constants in CONTRACTION_QUANTITATIVE.json, exponent upper from reciprocal Taylor sums. These are bounds for exact continuous diffusion at specified burn, NOT estimates of actual finite-step bias, nor permission to run future physical samples. For average over later true burn times could further weight e^-rt, still separate from time-discretization. Generic burn6 movie bias much larger than small arrow, so positivity of r alone not enough.

## 3. Actual field mean response strictly positive with quantitative lower
For H,H+δ (δ>0) true stationary diffusions coupled synchronously using common Brownian (pullback exists due contraction), w=X2−X1, x=(X2+X1)/2, m=Ew0. Exact finite difference:
 cube diff=3x²w+w³/4;
 active diff=2gP(∇x·∇w).
Hence stationary energy gives
 δm≥r A+κ B+γ u C+u D/24,
 A=E||w||², B=E K_w, C=E∫x²w², D=E∫w⁴.
Zero-mode stationary equation difference:
 δ=r m+(u/2)E∫x²w+(u/24)E∫w³−2g E∫∇x·∇w.
Cauchy each term against the exact dissipations:
 r m≤sqrt(rA)sqrt r;
 (u/2)|E∫x²w|≤sqrt(γu C)sqrt(u E||x||²/(4γ));
 (u/24)|E∫w³|≤sqrt(u D/24)sqrt(u A/24);
 2|g| |E∫∇x·∇w|≤sqrt(κ B)sqrt(4g² E K_x/κ).
Cauchy on four components:
 δ²≤δm [r+u E||x||²/(4γ)+(u/24) A+4g² E K_x/κ].
Upper response from synchronous energy δm≥r A≥r m², hence m/δ≤1/r. Lower is robust positive for any nearby fields using true radial bounds, not detailed balance or passive covariance. A≤δ²/r². Midpoint E||x||², E K_x ≤ averaged strict true endpoint moments, continuous bounds as δ→0. Using e=.84 with C38 and original actual H, limiting rigorous constants:
 M1≤28.0567653, G1=166.4277838,
 m_H derivative lower ≥0.0099226334855173,
 upper ≤0.688533988564433.
Exact rational endpoints in MEAN_CHARGE_QUANTITATIVE.json. This is substantially stronger than crude sup Db0 coupling-derived C_R bound.

Existence actual derivative: pullback stationary X_H^*(t) common Brownian via strict contraction. For nearby H+δ, difference pathwise ≤|δ|/r (start same at −T then T→∞). Difference quotient obeys linear random ODE with averaged segment Jacobian and constant e0. Its stationary integral rep ∫_{−∞}^t Φ_δ(t,s)e0 ds, fundamental matrix norm≤e^-r(t−s). As δ→0, finite-window coeff continuous, Φ_δ→Φ, tail dominated independent δ. Pathwise derivative exists ||∂H X||≤1/r; dominated expectation gives actual m_H, bounded as above. This pays true ordinary uniform-field mean susceptibility nonzero, not identification with RG magnetic h.

Mass sensitivity additional exact monotonicity: r2=r1+δ at same H, stationary coupling satisfies
 δ(E Z1−E Z2)≥(2 r1+δ) E||X2−X1||²,
 since drift difference extra −δ X2 and 2〈w,X2〉=Z2−Z1+||w||². Strict finite-difference because noise law not concentrated at zero. This is actual total radial moment response, NOT monotonicity of ξ=low variance ratio or proof of calibration Jacobian determinant.

## 4. Actual true charge-specific Dirichlet bound for square-gated B
Translation symmetry of actual stationary law and semigroup (true uniqueness). For charge q complex test f with mean0 (q≠0), derivative ∂_{X_k} f transforms with charge q−k. Integrate Γ2 gradient dissipation; using known lower gaps λ_(q−k) on each derivative, or λ0=0 if mean may be nonzero, yields improved charge bound
 λ_new(q)≥min_{k∈sphere}[r+κ K_k+λ_old(q−k)].
Proof: d/dt E||∇P_t f||²≤−2 min(...) E||∇P_t f||² by Hess²=Σ derivative energies; integrate true stationary variance dissipation. Start λ_old(q)=r for nonzero q, λ(0)=0. Repeated recursion corresponds path costs Σ(r+9κ|k_i|²), terminating at zero charge or residual base r.

The square real/imag gate is NOT continuously rotation invariant, so f,g not single charge. But under translation phases θ_j=π/2, each nonzero Fourier mode rotates by integer multiple π/2, square gate and circular noise invariant; f,g transform with character ±(2,1,0). Thus their spectrum only q≡±(2,1,0) mod4. Such q have |q|²≥5,L1≥3, q≠0. For any path q=Σ k_i integers, Σ|k_i|²≥Σ|q_j|≥3; one-step cost≥r+45κ, two-step≥2r+27κ, ≥3 steps≥3r+27κ. Five recursions with residual terminal cost≥6r. With maximal κ=1−θ≈.1792, min is 2r+27κ=7.74312225513503 exact binary rational. All charge harmonics in gated f,g satisfy same lower, orthogonal by translation, so true gated-charge symmetric Dirichlet gap≥7.7431. No assumption strictly harmonic gate.

Actual T=(L−L†)/2=L+Aρ, identity on centered f:
 ||Tf||_{H^-1}²=||Lf||_{H^-1}²−E||∇f||²≤||Lf||²/λ_charge−Dirichlet(f).
This is true upper but not numerical until actual population moments certified. Existing fine gated roots nominal conversion gives:
root0 ||Tf||H^-1≤10.30765, ||Tg||≤15.57280; actual two-trial nominal mixed fee.01233785, center−.00092377/common.00003583;
root1 ≤10.19638/15.72844, mixed .01238077, center−.00210119/common.00003587.
Both intervals still cross0, compare global r-only fee .0310/.0311. True charge gap substantially reduces conservative fee but not enough for nominal required .96/2.23. Directional current residual, actual stationary moments and original .004 lower still unpaid. Cannot use a true gap alone to pretend measured H^-1.

Next step separately: local numerical Strang consistency and actual true weak equation/burn formula. This page does not assert discrete global contraction.
