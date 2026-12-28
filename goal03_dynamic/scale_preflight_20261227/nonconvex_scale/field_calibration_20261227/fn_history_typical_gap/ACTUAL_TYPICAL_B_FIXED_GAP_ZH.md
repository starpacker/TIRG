# 原冻结 h=.004 的 B typical-gate 有号见证：解析 detector、真实生成元与未付的传播费用

适用独立校准 actual finite R3–5 continuous stationary diffusion、原 B frozen five-frame camera (a=(1,0,0), b=(-1,-1,0), c=(2,1,0))，不改变原 .004 帧距，不混原 MH。只读取既有六份已许可无序 static snapshots（逐原 receipt SHA核验）；没有读取时序、追加物理样本、打开确认或新物理运行。本报告只封存已完成数学/旧数据实验，未完成 directional actual H^-1 reference/total-current 计算。Gate D NOT PASS。

## 1. Predetermined bounded typical witness, actual fixed-gap law
对每一帧，Y 是原冻结 camera 的 gain-normalized 3 complex readouts（原 binary S, independent detector variance），定义 G(Y)=∏六 real component 1_{|Y_j|≤3}。f(Y)=Y_a conjugate(Y_b), g(Y)=conjugate(Y_c)，translation neutral cubic closure。Pair
 A(Y_i,Y_j)=G(Y_i)G(Y_j) Re[f(Y_i)g(Y_j)−g(Y_i)f(Y_j)].
整个五帧 F=[A(Y0,Y1)+A(Y3,Y4)]/(2·153)。Reversal odd，|F|≤1（每帧 complex amplitude≤3sqrt2，两项≤108sqrt2<153）。每个作用中的 pair 两帧六个 component 门控；未使用中间帧 Y2 **未门控**，不能当作 whole-five-frame typical gate。五帧 average 在 stationary true law 与单 pair 期望相同，而 reversal odd 不变。
检测器积分后 fbar,gbar 为 gated complex functions。定义 true stationary
 D(h)=Re Eρ[fbar P_h gbar−gbar P_h fbar],
 E_forward F=D(h)/153, signed forward−reverse contrast=2D/153.
若有真 |D| lower >0，则 Pinsker gives full five-frame KL lower ≥(2D/153)^2/2。只证明 pair 有界见证，不能用其替代 full KL upper。

## 2. Exact detector convolution、导数及 actual generator
各 standardized real component covariance v_i=frozen raw complex variance/(2 gain_i²)，σ=sqrt v. a=(-3−x)/σ,b=(3−x)/σ。
 p0(x)=Φ(b)−Φ(a),
 p1(x)=x p0+σ[φ(a)−φ(b)].
 derivative order n≥1:
 p0^(n)=[He_(n−1)(a)φ(a)−He_(n−1)(b)φ(b)]/σ^n;
 p1^(n)=p0^(n−1)−3[He_(n−1)(a)φ(a)+He_(n−1)(b)φ(b)]/σ^n.
Each fbar/gbar decomposes finite products of p0,p1，all derivative multi-indices order≤4 computed (analytic identities exact; scipy evaluations nominal floating). Fully preserves gate support/geometry.

Actual L on standardized detector coordinates: drift b_std=(Re/Im b_k)/S_k, diffusion coefficients d_j=1/(2 S_j²); hidden coordinates retained in b and derivative. Code evaluates true Fourier b_k=−(K+r)X−u/6 Pφ³+g P|∇φ|²+H e0, and L b_k=Db[b]−u N X+2g TrK e0. Jacobian Db on visible directions uses intermediate φ²_{k−q} from full FFT, even outside retained sphere，未错误截断三次卷积. 
For any camera function U,
 L U=Σ b_i U_i+Σ d_i U_ii;
 L²U=Σ (L b_i) U_i+Σ_{ij}(b_i b_j+2d_j∂_j b_i)U_ij+2Σ_{ij} b_i d_j U_ijj+Σ_{ij} d_i d_j U_iijj.
Analytic generator identity under stationary true moments，actual finite R C∞ detector convolutions and polynomial drift ensure required finite L² domain via localization. The numerical evaluation uses old unordered full snapshots only.

## 3. Fixed h rigorous-form propagation certificate, nominal values do not establish it
D0=Re E[fbar Lgbar−gbar Lfbar]. Actual semigroup stationary L² contraction, Taylor-Duhamel yields
 |D(h)−hD0|≤h²/2 (||fbar||₂||L²gbar||₂+||gbar||₂||L²fbar||₂).
Alternative uses forward generator only: ||(P_s†−I)f||²≤2 Re〈f,(I−P_s)f〉≤2s||f||₂||Lf||₂. Therefore
 |D(h)−hD0|≤(2/3)h^(3/2)[sqrt(2||f||₂||Lf||₂)||Lg||₂ + sqrt(2||g||₂||Lg||₂)||Lf||₂].
Both identities rigorous for true stationary moments; choose min of upper fees. All L² norm evaluations below are NOMINAL old finite-step finite burn data, not population certificate.

Fine six roots: D0 all negative. R3 −.27136348 (chain SE .43279229), −.61724061 (.38153164); R4 −.44322537 (.09625711), −.75674688 (.47429024); R5 −1.78743556 (.19243193), −.14839458 (.17100692).
hD0 raw: −.00108545,−.00246896; −.00177290,−.00302699; −.00714974,−.00059358.
Min nominal propagation fees raw: .02675543,.02677885; .20146965,.13245458; .13067326,.03298163, approximately10.85–113.64× |hD0|. All intervals cross zero even before SE. Hard gate derivative amplification severe near3. All 12 coarse/fine rows, both fees and all negative/positive retained. True population D0 sign NOT established even if six nominal signs coincide. Cannot use hD0 alone as actual original .004 lower.

## 4. Exponential-matched forward trial and sharper signed two-trial target
Same test, no gate/window changes. Let R_f=Lf+λ_f f,R_g=Lg+λ_g g. Source OU λ_f=K_a+K_b+2m,λ_g=K_c+m; separately λ crossfit from other fine root residual least squares, held both levels. Neither changes W or selects sign.
Exact forward semigroup variation for P_t f-e^-λf t f. Write C=Re Efg and B=Re EΣd_j f_jg_j. True stationarity gives Re E[fLg+gLf]=−2B. Freezing residual P_s R at s=0 in single-trial formula center
 .5 D0(F_f+F_g)+B(F_f−F_g),
 F_i=(1−e^-λ_i h)/λ_i,
 with rigorous forward contraction residual fee ≤(2/3)h^1.5[sqrt(2||f||||Lf||)||Rg||+sqrt(2||g||||Lg||)||Rf||].
Nominal source R3 fee≈.00457 (vs prior .0268), still crosses0; source and crossfit all six fail. All24 coarse/fine rows retained. Actual stationarity cross defect recorded but not silently zeroed on sample.

More useful exact two-trial identity (root independently derived): u_f(t)=e^-λf t f, u_g similarly, trial residual r_f=∂_t u_f−L u_f=−e^-λf t R_f, adjoint residual r_f†=r_f+2T u_f, T=v·∇.
D(h) equals
 Re[〈f,u_g(h)〉−〈g,u_f(h)〉−∫(〈u_f(h−r),r_g(r)〉−〈u_g(h−r),r_f(r)〉)dr]
 +Re∫_{s+r≤h}[〈r_f†(s),P_{h−r−s} r_g(r)〉−〈r_g†(s),P_{h−r−s} r_f(r)〉]dsdr.
Center simplifies exactly F(λf,λg;h) D0, F=(e^-λg h−e^-λf h)/(λf−λg), continuous repeated rate. Cross covariance C cancels identically; no empirical stationarity correction required.
Swap time labels in common r_f,r_g pair:
 error double integrand =
 〈r_f(s),(P−P†)r_g(r)〉 +2〈T u_f(s),P r_g(r)〉−2〈T u_g(s),P r_f(r)〉.
This eliminates pure symmetric passive propagation error. Conservative common fee≤h²||Rf||||Rg||, or sharpen with actual T propagated hidden residual (not paid). Actual stationary symmetric Dirichlet A_ρ=−ρ^-1 divρ∇, energy dissipation ∫||A_ρ^1/2 P_t r||²≤||r||²/2 gives mixed fee ≤sqrt(2h) ||T u_f||_{L²_s H^-1}||r_g||_{L²_r L²}+swapped. H^-1 here true ρ Dirichlet dual, no known actual gap assumed. Exponential trials replace time norms with sqrt(F(2λ_i;h)) times static ||Tf|| or R_i.

Concrete fine nominal source-rate targets (raw):
R3 centers −.00092377/−.00210119, common fees3.5834e−5/3.5870e−5, leaving positive margin .00088793/.00206532. If ||Tf||H^-1=||Tg||H^-1 both bounded, sufficient maxima .9594/2.2306 to pay mixed fee (ignores D0 sampling error). R4 center−.00150881/−.00257609, common .00611038/.00231134 (root0 no margin unless actual antisymmetric common residual sharpened; root1 equal norm target .03540). R5 center−.00608472/−.00050516, common .00155569/.00019728, equal norm target .66069/.14330. Crossfit rates barely change. These thresholds are useful future actual directional-current targets, not measured H^-1; current reference and remainder have not been bounded in this work. Do not replace by global raw drift or assert T small. Actual full KL upper also unpaid.

## 5. Typical vs latent rare: strict independent leakage prices
A gate |Y_real|≤3 is observed-camera typical, **not** proof hidden field typical. For pair term's 12 active real coordinates, if actual latent standardized component |O|>4 and measured component passes≤3, noise must cross 1. Exact binary frozen max v and Gaussian one-sided exponential bound with conservative signed two-direction union24 factor yields fee ≤1.10881830310832043e−39 (normalized |F|≤1; average pair terms preserves fee), in CAMERA_GATE_TAIL.json using directed rational positive Taylor inverse. No steady approximation.

Root prior rigorous complete latent radial path tail at T=.016, broad calibrated physical parameter bound, V=exp[θR³(z²−400)], θ=4757/800000, z=Z/R, supplied stopping proof. Independently reuse exact positive Taylor rational algorithm for threshold21 (requested) and23:
signed normalized leakage threshold21 R3 .00681302414484279925; R4 5.32717992051135111e−7; R5 1.51690219567714145e−13; R6 3.17096518926390369e−23.
threshold23 R3 4.98312225635145601e−9; R4 1.52155570941893343e−21; R5 5.94700613845990884e−42; R6 2.59707438351301918e−72.
R3 threshold21 fee may exceed candidate normalized signal; cannot silently replace user threshold. Threshold23 separate ledger. All six old unordered roots had nominal 0 latent camera component>4 or radial>23 among samples, but this is not certified probability. These strict leakage bounds pay only removal of defined rare events from normalized bounded test, not derivative propagation or uniform typical current lower.

## 判决
True stationary analytic detector, Taylor and exact signed two-trial identities are valid. Nominal finite .004 single/exponential trial enclosures all cross0. Two-trial provides explicit unpaid actual directional H^-1 and hidden propagated residual targets, especially R3; no new directional reference/total H^-1 bound computed in this packet. True population statistical/mathematical moment prices, true mixed source dominance, full five-frame KL upper and uniform scale still missing. No claim Gate D PASS, no physical acquisitions.
