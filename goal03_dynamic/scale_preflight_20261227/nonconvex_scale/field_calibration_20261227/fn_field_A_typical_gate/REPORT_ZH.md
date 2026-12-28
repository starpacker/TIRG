# 原 h=.004五帧的 A typical-field bounded pair 见证：有号 OU+一次真漂移传播、严格余项失败与采购可行性

**明确 typical-field，不依靠 far-tail。** 原 R3–5 continuous active fixed physical g,H,r,u，原 A camera、原 h=.004、原 Gaussian detector，五帧总预算不变。没有新增物理轨迹，不读确认集。旧 unordered static snapshots 仅用来计算发展诊断，不能给 true stationary population KL 或实际 finite-gap sign。原 Gate D 未通过。

## 1. Source freeze and actual bounded typical test

 FROZEN_TYPICAL_MENU.json 确切固定 gate 和已由 Gaussian source 选定的 A transverse endpoint2, λ=1.25；之后 source-only FROZEN_PAIR_MENU.json 固定同五帧中 pair (0,1) 和 (3,4) reversal-odd test average。每 pair mean M=(Y0+Y1)/2, residual R=Y1−Y0。Gate g(M)=Π_i g1(M_i), g1 plateau |y|≤2, |y|≥3 exact zero, taper t=|y|−2∈[0,1]:
 g1=1−[126t^5−420t^6+540t^7−315t^8+70t^9].
C⁴ compact gate, reversal-even, exact observed mean standardized coordinate support [-3,3]^6. Pair contrast uses sin(ℓR_c)×original source finite closure Fourier terms on M, deconvolution updated mean Γ/2; ℓ chosen only Gaussian latent+detector variance at .004. Exact binary coefficients abs sum below normalizer 5/2^51, so |T_pair|≤1, average T≤1. Reversal whole movie exchanges pairs and negates each, Δ=Eforward T−Ereverse T=2Eforward T. Lower valid for full movie through bounded witness; no independent-frame assumption. This is separate development test, not original full-KL acceptance modification or acquisition.

## 2. Deterministic Gaussian Q pair and signed first insertion of true physical drift

Given old unordered actual state X0, no generated trajectory:
 Y0 standardized initial+detector, Y1 after reference diagonal Gaussian OU Q_h + independent detector. M,R jointly Gaussian per coordinate, conditional R|M exact. Gate mean expectation factorizes across six coordinates; conditional phase residual shifts mean-char frequency. Derivatives through order4 wrt terminal standardized mean exact by conditional mean chain rule; per-coordinate piecewise polynomial gate integrated deterministic Gaussian quadrature split at −3,−2,2,3 (12/20 point agreement max 9.1e−10 derivative fixtures). Exact mode-product factorization independently checked vs complete source Fourier sum (value and mixed derivatives, no missing coefficient). For speed, source-only dense cubic interpolation grid step .002 verified at fixed source nodes, worst derivative errors lag0 1.46e−8, lag.004 2.94e−9 (numerical diagnostic, not directed population proof).

Actual R=L−L_G=D·∇, D=(m−r)X−u/6 Pφ³+g P|∇φ|²+H e0. Exact first-Duhamel term
 P_h−Q_h=∫ Q_τ R Q_(h−τ)dτ + second residual (outer actual P).
Conditional OU insertion Xτ, terminal Y1: polynomial Stein identity
 E[D_i(Xτ) ∂_μi T] =
 Σ_{|α|≤3} E[∂^α D_i(Xτ)] Cov(Xτ,Y1)^α/α! ×∂_μ^{α+e_i} E T,
with terminal physical derivative scale exp(−a_i(h−τ))/(√2 S_i). Actual full Fourier cubic/gradient quadratic and true H retained, conditional Gaussian trace of cubic exact, nonzero camera H term absent only by direct zero mode. Polynomial derivative sparse convolutions in explicit physical real Fourier basis, φ² full FFT available outside native projected sphere for correct derivative. Integrate signed all terms before norms with four point time quadrature. Only Q transition analytically evaluated; no actual evolving physical field bought or reconstructed. Also direct short actual generator nominal derivative from actual b of same static X0 and pair test derivatives at h=0. Actual nominal finite h Q+first not actual P. At h0 exact projected conditional Q pair test zero (independent detector identical conditional on X0).

## 3. Existing static roots nominal results and no reproducible positive sign

All original SHA256 receipts verified; both old roots of each R, 150×4 unordered states per level. First evaluate fixed camera only, then same frozen test with 24 cubic orientation averaging (not 24 independent samples), exact three stationary L-zero controls: polynomial closure, ungated sine closure, same compact gated sine closure. Fit centered covariance variance-only on other root fine, freeze and apply held fine/coarse; no sign-based witness tuning. Preserve every raw and controlled root, coarse/fine.
Fine controlled Δ=Q+one signed drift insertion (nominal chain SE):
| R | root0 | root1 |
|---|---:|---:|
|3|−.000101875 (.000260113)|+.000266845 (.0000565704)|
|4|+.000263269 (.000153936)|+.000211657 (.000232023)|
|5|+.000425873 (.0000713533)|+.000006037 (.000292455)|
Same controlled true short derivative nominal:
R3 −.0749967/.124977, R4 .143216/.117773, R5 .211824/.0244179; chain SE .139634/.0351813, .0810509/.129028, .0354947/.146745. R3 root signs opposite, R5 second root inconclusive. No independent population probability certificate; static roots finite burn/step, not true independent stationary movie samples. No source-only new sign tuning. Nominal signal scale 10^-4–10^-3 cannot be treated lower.

## 4. Strict actual second residual failure and full movie upper separation

For fixed initial x (parameter of detector-integrated terminal f_x), D polynomial. Compact gate derivative sup |g1′|=630/256, |g1″|=2520(3/14)^3/√7. Bound terminal physical gradient norm C1≤27.884071 and Hess Frobenius≤795.246826 (directed) from gate and phase derivatives. Q contraction on gradient/Hessian. Exact double Duhamel outer actual P:
 P_h−Q_h−∫Q RQ =∫_{s,t≥0,s+t≤h} P_(h−s−t) RQ_s RQ_t.
Uniform over x parameter:
 |R Q_s RQ_t f_x(X)|≤||D(X)||[C1 E_Qs(X)||JD||+C2 E_Qs(X)||D||].
Actual drift polynomial envelope ||D||≤|H|+|m−r| ||X||+g√N Kmax||X||²+(uN/6)||X||³; JD derivative corresponding. Q_s Gaussian Minkowski shift ≤3^(1/4)√(2Nh) for p≤3. Stationarity of actual outer P then permits actual stationary moment upper independent of initial param. Existing strict true radial exponential tail p(z)≤exp[−γR³(z²−400)], z=||X||²/R≥20, exact moment integration, conservative gamma=.0066. Multiply triangular area h²/2 and factor2 contrast, directed true second residual fee upper:
 R3 3.049498922e6, R4 5.004831728e7, R5 6.329600435e8.
This very loose but rigorous envelope fails enormously compared nominal 10^-4. Cannot declare true Q residual tiny from signed first correction or Gaussian source. Both actual stationary expectation of the first trial and sharper signed double insertion remain unpaid. Even though gate localizes observed mean, full hidden field polynomial forces persist. Root's separate strict rare latent path KL (Z/R>25) tiny does not control typical conditioned core.

This is a **lower-witness attempt**, not a full movie upper. True 5-frame upper from actual full path data processing I≤T EPR (T=4h=.016). Existing directed actual EPR upper R3/R4/R5 11752.69/24313.51/103456.73 yields very loose full movie I≤188.044/389.017/1655.308 nat. Root stronger rare component at Z/R>25 R3 .001696633 μnat, R4+ negligible; typical conditioned full core unresolved. We do not confuse small gate signal with small full KL. No meaningful actual I_A<I_B from these bounds.

## 5. Pure mathematical acquisition feasibility — recommend do not acquire with current witness

acquisition_preflight.py deterministic Gaussian reference Q covariance only; no actual movie sampling. For stationary mathematical Gaussian Q and original detector, pair mean and contrast independent; exact factorized compact gate trigonometric integrals. Cross 0,1 &3,4 covariance via joint Gaussian conditioned residual on pair means; conditional 2D quadrature split at gate boundaries. For detector averaging, two independent detector replicas sharing same latent path give Var(E[T|latent]); for antithetic Gaussian latent paths with same X0 and opposite Brownian increments (and opposite detector innovations), cross covariance exact V(2exp(−a(t+s))−exp(−a|t−s|)), detector cross −Γ at same frames. 24/48 quadrature independently agree:
 reference pair Var=.00789071976407; cross disjoint pair −.000190687723386;
 five-frame pair average Var=.00385001602034;
 detector Rao–Blackwell Var=.00349148940814;
 opposite-noise antithetic average Var=.00141561100025 per **independent pair** (two latent paths);
 antithetic with detector averaging Var=.00127436886273 per pair.
These are mathematical reference variances, **not bounds on actual** active stationary path variance. Pairing reverse of the same sampled movie simply negates T and does not create independent data. Orbit averages estimate same expectation under symmetry when full field available, not additional independent movies or extra camera budget. No actual antithetic variance asserted.

For actual independent true stationary movies, |T|≤1, Δ=2 E T. A 95% two-sided desired half-width |Δ|/2 uses ε=|Δ|/4 for mean T. Distribution-free Hoeffding n≥2 log(40)/ε² =32log(40)/Δ². This applies to independent *pair averages* too (two physical paths per sample). If variance truly bounded by reference v (unproved), Bernstein n≥2(v+2ε/3)log40/ε². Reference normal nominal also shown but not rigorous probability bound.
|hypothetical |Δ| | actual distribution-free independent movie units | reference-variance Bernstein paths | reference detector-averaged antithetic pairs (2 paths each) |
|---:|---:|---:|---:|
|.0001|11,804,414,254|45,643,925|15,239,919|
|.000267|1,655,853,534|6,448,749|2,183,854|
|.000426|650,466,963|2,550,492|875,118|
At optimistic R3 positive nominal .000267, even Gaussian-reference variance planning ~6.45m paths or ~4.37m physical paths in independent antithetic pairs; actual distribution-free bound vastly higher. Actual R3 held roots opposite signs, so true Δ not established at this magnitude. Existing 600 unordered states/root cannot validate actual stationary response or independent movie CI. **Do not buy new trajectories for this witness without much stronger signed analytic certificate or drastically improved independent typical-field witness**. User prioritizes original finite h actual KL; current work identifies bottleneck and avoids massive low-value acquisition. No unauthorized experiments.
