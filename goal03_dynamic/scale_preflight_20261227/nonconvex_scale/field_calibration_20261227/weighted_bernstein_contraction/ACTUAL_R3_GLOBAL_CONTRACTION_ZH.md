# 真实 R3 独立共轭场连续 Galerkin 的全局同步收缩：精确加权 Bernstein SOS 证书
**Strict actual continuous generator theorem.** 原 R3、真实 u=1,g²=.0004,r=1.4523611275675177>0,H 不改。全 123 实 Fourier modes、实际 sharp projector、真实 quadratic active 和 quartic restoring 非线性全保留。没有新增物理轨迹，不依赖静态样本估计、Gaussian stationary law、或者 local PDE pointwise comparison（此前已证 latter 不适用于 Galerkin）。

## 1. Exact degree3 univariate weighted Bernstein inequality
对任意实 trigonometric degree≤3 的 w(θ),x(θ)，
 **∫ w² |x′|² ≤ (185/4) ∫ w² x².**
这是 exact rational SOS certificate 而非数值猜测。令 basis b=(1,cosθ,sinθ,cos2θ,sin2θ,cos3θ,sin3θ), w=Σ a_i b_i,x=Σ b_j coeff_j，令 49 个 product coefficients z_ij=a_i coeff_j。目标 form (185/4)||wx||²−||wx′||²。四因子 exact Fourier integration 生成 rational Gram Q0（代码用所有 basis 的2倍以消去分母，再 overall scale 64）。可加入 tensor rank1 relations z_ij z_kl=z_il z_kj 而不改表面 polynomial；通过 Douglas–Rachford 数值寻找 positive candidate，随后 rounding/reprojection 在**每一个** sorted (i,k),(j,l) coefficient group 上恢复 exact rational coefficient sum。最后对 integer-scaled symmetric Gram 作 exact Fraction LDL；49 个 pivots 全部严格正。数值 eig margin 2.1791e−4 仅诊断，证明依靠 exact coefficient identities+exact positive pivots。见 WEIGHTED_BERNSTEIN_DR_CERTIFICATE.json（scale=256000000），certify_weighted_bernstein_dr.py（search reconstruction），verify_weighted_bernstein.py（independent rational check）。无物理样本参与。

## 2. Actual 3D real drift 的全局 one-sided inequality
每个固定另外两个空间坐标的切片，w,x 均 degree≤3 in θ_i; actual physical ∂i=3 ∂θ_i (K_k=9||k||²)。三维逐切片积分：
 ||w∇x||²≤3·9·185/4 ||w x||² =1248.75 ||w x||².
对实际全场 x 与任意实 increment w，真实 Jacobian quadratic form
 〈w,Db(x)w〉=−||∇w||²−r||w||²−(u/2)||x w||²+2g∫w ∇x·∇w.
投影 P 在配对中确切消掉（w retained）；H Jacobian0。Cauchy and complete square:
 2g∫w∇x·∇w − (u/2)||xw||² ≤ (2g²/u)*1248.75 ||∇w||².
R3 g²=.0004,u=1，factor=0.999 EXACT。因此
 **〈w,Db(x)w〉 ≤ −r||w||²−0.001||∇w||² for ALL real actual configurations x,w.**
line integral in configuration space yields global monotonicity/coercivity inward, even though real-space pointwise order preservation fails. For actual user-approved independent r>0, rate r. This strict proof relies on R3 bandlimit and actual parameters; cannot extend automatically R4–6 (degree increases, dimensionless constant can change, r can be negative), cannot infer critical dynamical exponent. Original zero-field protocol if same r,g,u,R3 also mathematically satisfies inequality independent H, but don't assume original r matches.

## 3. Actual quantitative stationary mixing and true symmetric Dirichlet spectral gap
Same Brownian coupling of actual continuous SDE dX=b(X)dt+sqrt2 dW gives
 d||X_t−Y_t||²/dt≤−2r||X_t−Y_t||²,
 ||X_t−Y_t||≤e^(−rt)||X0−Y0||, W2 contraction exact. Actual invariant law exists uniquely by previously proved global radial Lyapunov. Therefore
 W2(μ P_t,ρ)≤e^(−rt) W2(μ,ρ)≤e^(−rt)(sqrt E_μ Z+sqrt E_ρ Z).
Gradient flow derivative yields |∇P_tF|²≤e^(−2rt) P_t(|∇F|²). Stationary integration and ∂_t Eρ(P_tF)^2=−2 Eρ|∇P_tF|² give actual global
 **Varρ F ≤ (1/r) Eρ|∇F|²**, i.e. true symmetric A_ρ spectral gap≥r. No passive surrogate. Same gradient estimate with Cauchy weights gives standard entropy integration: Entρ(F²)≤(2/r)Eρ|∇F|² for true continuous stationary law. In particular for any centered unit real linear X coordinate, mgf≤exp(s²/(2r)) by entropy method. This is fixed R3, no uniform R or matched detector whitening yet.

## 4. Actual continuous burn fee for original 5-frame observable
For any |F(movie)|≤1, under same Brownian coupled actual starts after burn B, conditional detector Gaussian KL between the two coupled movies≤½Σ||Γ^-1/2 C ΔX_j||². Pinsker, data processing, Jensen gives absolute bounded-witness expectation error
 ≤ sqrt[Σ_j e^(−2r jh)/n_min] e^(−rB) (sqrt E_μZ+sqrt Eρ Z).
n_min lower .000223 for frozen engineering detector; h=.004. The exact radial Z upper from previous reports can be used. If initial μ is prescribed Gaussian or bounded old anchors, its second moment known directly. This gives an actual quantitative continuous burn-error upper, unlike old finite-burn SE-only diagnostics. It applies to true continuous dynamics; numerical split integrator discretization/its own stationary bias not automatically paid. Existing old coarse/fine roots burn6 may not meet desired 10^-4 or 10^-6 error under coarse bound; future physically authorized validation can choose explicit burn, independent roots and refinement.

This is a new rigorous **actual R3** contraction/mixing/response tool; Gate D not through. Typical .004 signed contrast, full KL upper core and critical R-uniform Jp still unpaid. No newly executed physical model or confirmation sets.
