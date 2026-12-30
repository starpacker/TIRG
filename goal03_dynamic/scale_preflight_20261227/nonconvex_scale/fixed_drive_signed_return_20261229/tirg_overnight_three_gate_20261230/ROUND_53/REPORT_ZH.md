# 夜间并行轮 53：原真实 R3 A 四次与 B 三次同时非零；固定原共有读头时两种新通道均为二次恢复

**Gate D OPEN。** 0 新物理积分。继 ROUND51 actual B cubic，本轮追溯原 A 受保护真实 c-leg full-domain 四次有号证书，核清 **中央差 T 与 raw quartet W 的 h 因子**，从而在同一原真实固定驱动、同一 .004 帧距 R3 严格认证 d_A=4 与 d_B=3 两者皆非零，弱 detector noise elasticity 恰为 8 与 6。另直接证明固定原 shared center readout（原五帧的子观测）时，A/B 的弱额外传感器都产生 strictly quadratic KL 恢复，不是总 Hermite 阶指数。将 A phase-quartet 的隐藏三角 latent projection 与 B rotated c-leg 的测量 Hermite 系数相连，精确指出静态 overlap 与 detector factors。保留原 conditional physical/statistical premises，无实际 I_A/I_B 新采样、噪声或 physics 改动、无 Phase04。

## 2. 追溯 actual A fixed-drive phase-quartet，不能遗漏帧距 h

原 [A quartet increment](https://github.com/starpacker/TIRG/blob/b74cc47b0ac8817d2ab1b73ccbfc7719ef5ec6f3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_history_R3_A_fixed_quartet_increment/REPORT_ZH.md) 与 [actual finite-gap overlap](https://github.com/starpacker/TIRG/blob/b74cc47b0ac8817d2ab1b73ccbfc7719ef5ec6f3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/fn_history_original_typical/FINITE_GAP_OVERLAP_ZH.md) 确认 original r=u=1,H=0,g=.02,R3 123 real modes, h=.004 engineering, A a=(1,0,0),b=(1,1,0),c=(1,2,0).
W^*=X_a bar X_b², m_{h,c}=E[(X_c(h)−X_c(−h))/(2h)|X0], protected
  T_A=2 Re E[W^* m_{h,c}]∈[9.1726983420694e−6,1.5121371965365576e−5].
By true stationarity E[W^*(0) X_c(−h)]=E[X_c(0) W^*(h)]:
  **W_A := Re E[W^*(0) X_c(h)−X_c(0) W^*(h)] = h T_A.**
Thus actual raw pure quartic contrast ≥**3.66907933682776e−8**. This matches exact raw lower independently quoted in [A gated completion §3](https://github.com/starpacker/TIRG/blob/b74cc47b0ac8817d2ab1b73ccbfc7719ef5ec6f3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_history_R3_A_gate_completion/REPORT_ZH.md); we do NOT use its D3 gated signal or assume gated full dominance. Prior true stationary source/time propagation certificate in A signed phase sector, not a new derivative test or Gaussian model.

Independent centered original circular noise preserves mean of analytic complex quartet even though b appears twice with same conjugation: E η_b²=0. There is no opposite charge pair in a+c−2b. This is a genuine forward-reverse quartic moment and exactly one extra c factor.
Combine ROUND51 actual B c-leg signed |W_B|≥4.985072388e−6 (other two protected aggregate rows additionally). True symmetry kills all time-odd terms of degree≤2 in each camera, A degree3 excluded by translation charge, B true cube available. Thus at actual fixed R3 h=.004,g=.02:
  **d_A=4 exactly, d_B=3 exactly**, under same archived original conditions, not only possible/minimum eligibility.

## 2/3. Exact full five-frame Hermite coefficient for A, nonzero finite-noise lower

Original detector circular complex variances ν_a=.0007476619160650642, ν_b=.00043839161449976796, ν_c=.0002236587457687685 (noise design only, same raw units as W, each real quadrature variance ν_i/2). Whiten z_k=(Re X+i Im X)/sqrt(ν_k/2). For one frame edge use pure degree4 test ᵛ^F=Re[z_a(j) z_c(j+1) bar z_b(j)^2], reverse placement ᵛ^R. Repeated b complex square belongs pure degree2 Gaussian chaos (x_b²−y_b² and −2i x_b y_b; traces cancel). Each ᵛ pure degree4, actual whitened ordered moment difference ±W_A/s_A where s_A²=ν_aν_cν_b²/16.
Standard Gaussian quadratures independent; E|z_a|²=E|z_c|²=2, E|z_b|⁴=8, uniform phase yields
  ||ᵛ||²_γ=16.
All 4 adjacent edges ×2 placements orthogonal since distinct frame-mode chaos multi-degree/slots, NOT independence of physical observations. Bessel on true degree4 Hermite difference gives
  **K_A:=.5||P_{A,4}||²≥K_{A,c}:=4 W_A²/(ν_aν_cν_b²)>.16755**
directed exact rational (display .16755545645932657). ᵛ uses extra coordinate, orthogonal to shared-only terms, so same lower for leading conditional extra coefficient of Δ_A (note full K_A may also contain shared arrow, not equal to K_{A,c}). This corrects earlier only upper O(ε⁸) into strict leading positive.

Fixed polynomial ᵛ_sum=Σ_edges(ᵛ^F−ᵛ^R) expands exact 48 signed real monomials including repeated b powers. `certify.js` Gaussian algebra gives norm²=128, fourth moment172032, normalized kurtosis=21/2 exactly, L^4²<4 at unit L². Normalized contrast squared≥2 K_{A,c} ε⁸ in weakened detector amplitude ε. ROUND51 actual reference Gaussian comparison L² likelihood norms≤2 for ε≤1/64 (here A same shell variances/precisions). Hellinger-Cauchy yields **I_A(ε)≥(K_{A,c}/16) ε⁸>.01047 ε⁸**, no asymptotic remainder needed on this small interval. This is mathematical weaken-detector comparison, not numerical estimate at original high SNR. Any finite positive sensor amplitude preserves nonzero raw polynomial contrast (Gaussian injectivity).

Combine exact global finite-R convergence ROUND46 and actual nonzero coefficients:
  **I_A(ε)~K_A ε⁸ with K_A> .16755; I_B(ε)~K_B ε⁶ with K_B>25.72** (ROUND51 B 24 orthogonal tests).
  Both Δ_A and Δ_B leading degrees also exactly4/3, since witnesses have extra and shared-only cancels.
Thus at same *fixed physical system* mathematical detector noise std σ_det=ε^-1→∞, −d log I_A/d logσ_det→8, B→6 (ROUND50 heat-flow derivative). In particular
  **I_A/I_B∼(K_A/K_B) ε², quad I_A/I_B²∼(K_A/K_B²) ε^-4.**
Actual positive coefficients both finite, so slope of last ratio +4 in log noise std arises purely from detector degree difference even if physical dynamics unchanged. Do NOT read this as Jp RG exponent or critical θ; this is an actual R3 illustration of why independent detector normalization matters. Fixed R3 independent-movie detection scales σ_det^8 vs σ_det^6 in large noise, separate from same-box original detector Chernoff proof ROUND52 and true critical detection not yet established.

## 2/3. Actual weak-extra recovery with original shared CENTER sensor kept fixed, both A/B exponent 2

Earlier ROUND50 distinguishes weakening all channels vs fixing existing shared movie; conditional mean degree of extra need not equal joint degree. Here can prove strictly at **original shared sensor noise**, not merely generic shared amplitude, for a mathematically selected sub-observation of original frozen movie: S=two shared a,b measurements at central frame j=2; E=only the extra c at original frames j=1,3, keeping time reflection compatibility. Use no new measurements; this is data-processing subset of already specified five-frame observation, not altering actual camera acceptance. Under reversal P_S=Q_S exactly (center stays). 
Let η>0 amplitude for shared (original η=1), ε extra amplitude. Let G_A(S)=z_a bar z_b² (or G_B(S)=z_a z_b with B signed c=−(2,1)), and U_± latent whitened signed extra at center±h. Independent circular noise implies E[G_A(S)|X0]=η³ G_A(Z_S), B η². For extra conditional latent mean difference
  D_+(S)=E_P[U_+|S]−E_Q[U_+|S]=E_P[U_+−U_-|S],
with D_- =−D_+. Regard complex as 2-vector; v(S)=(Re G,−Im G) so Re G U_+=v·U_+ (conjugate orientation included). True actual contrast:
  **E_{P_S} v·D_+ = η^{r_C} W_C/s_C, r_A=3,r_B=2**
(up to fixed sign), for every η>0. Since raw W_C strictly nonzero, D_+ cannot vanish a.e. And Cauchy
  E||D_+||²≥η^{2r_C} W_C²/[s_C² E|G_C|²].
Both cameras thus have actual conditional extra first moment nonzero for every positive shared sensor amplitude in this center sub-observation, including actual η=1. For pair U=(U_-,U_+), conditional moment coefficient from ROUND50:
  **I_{center+extra,C}(η,ε)~ ε² E_{P_S}||D_+(S)||²**,
because shared center KL zero, and half the squared pair mean difference =single endpoint square. 
This is a physical example of **quadratic conditional measurement recovery for A and B** despite total detector exponents8,6. If conditioning instead all five shared frames, P_S and Q_S need not coincide; do NOT transfer this nonzero conditional mean theorem to full shared history without new proof. Original full I≥submovie I, but conditional full extra Δ not ordered by this DPI alone.

Actual lower coefficients at η=1, no conditional posterior integration needed. Comparator centered complex modes independent, actual density L² norm≤sqrt(1+σ²)<1.1. Observation retains same bound via conditional expectation. Let C_a=2(1+η²/(q_aν_a)), C_b analog, comparator observed shared complex total variances. Cauchy:
  E|G_B(S)|²≤1.1√Eγ|G_B|⁴=2.2 C_a C_b,
  E|G_A(S)|²≤1.1√48 C_a C_b²≤7.7 C_a C_b².
At actual η=1, exact directed rational bound on these coefficients:
| subobserved channel | E||D_+||² lower |
|---|---:|
| A center + c± | **>8.01398×10^-9** |
| B center + c± | **>2.49137×10^-5** |
Both true conditional original data premises. Two lower bounds not an ordering proof for extra-only detector; A upper not given. These are weak-extra leading coefficients, not KL at ε=1.

As η→0, translation charge implies lowest shared coefficient of this conditional mean is exactly r_A=3/r_B=2 (actual same witness establishes nonzero). Gaussian ratio analytic in η and lower near1 as ROUND46/50, so true sequential weak-shared coefficients scale η⁶ vs η⁴; center polynomial moments tend to ||G_A||²_γ=16 and ||G_B||²_γ=4. Thus nonzero leading prefactors ≥ W_A²/(16 s_A²) and W_B²/(4 s_B²), respectively. This explicitly connects measurement order to presence/absence of previously observed phase reference, rather than universal extra sensor exponents determined just by total joint degree.

For the **full original five-frame shared** S, actual A(3,1) and B(2,1) coefficients now both nonzero at fixed h; ROUND50 analytic N_{*,1}(η) theorem gives generic η>0 conditional extra mean degree1 for both (possible isolated η zeros; original η=1 not certified there). The exact two-amplitude order cone of ROUND50 still stands, and sequential weak-shared first-extra coefficients have the above same η powers (full Hermite norm with more time indices). This is mathematical observation-mechanism audit, no altered acquisition or Phase04.

## 3. Direct actual latent J·overlap-type projection relation in the *measured Hermite witness*, including detector normalization

Use actual original A highest charged c leg, hidden e=(0,1,0), Q=X_e X_b. Original [finite gap overlap](https://github.com/starpacker/TIRG/blob/b74cc47b0ac8817d2ab1b73ccbfc7719ef5ec6f3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/fn_history_original_typical/FINITE_GAP_OVERLAP_ZH.md) defines M=Re E[W^* Q], G=E|Q|², ell_h=Re E[bar Q m_h,c]. Actual stationary projection C=2M ell_h/G. The rotated B triangle (a→e,c_B→c by x↔y, b fixed) is same original true model/noise, and its signed c-leg raw W_B=2h ell_h (complex conjugation orientation leaves real contrast). Thus exact actual one-witness projected raw amplitude:
  **W_A,proj = h C = (M/G) W_B,c.**
Original [54% actual signed dominance](https://github.com/starpacker/TIRG/blob/b74cc47b0ac8817d2ab1b73ccbfc7719ef5ec6f3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/fn_history_original_typical/ORIGINAL_R3_FINITE_GAP_DOMINANCE_ZH.md) rat grid gives C>.54 T_U≥.54 T_A, and C>|T_A−C|. Therefore the real projected triangular channel is dominant over residual in this one actual quartet pairing at original h. It is not a KL share, not all A information and not proof of Jp vs J² across ξ.

Compare only the Gaussian Hermite witness coefficient contributions defined above for A c-leg and B c-leg; no sum with other nonorthogonal physical directions. If A raw amplitude were replaced in that **mathematical projected witness calculation** by W_A,proj (not a different physical experiment),
  **K_A,c^proj / K_B,c = (M/G)²/(2ν_b).**
The factor 1/(2ν_b) follows exact normalization with repeated b and Gaussian polynomial norms 16 vs4; do not claim universal dimensionless p without detector scaling. Actual archive intervals |M|∈[.000005389860272256,.000028969709809066], G∈[.0026887284485837,.0052748722896675] certify directed
  **.00119080≤K_A,c^proj/K_B,c≤.13240433** (finite-box witness coefficient ratio).
Since C/T_A>.54, true total A c witness coefficient K_A,c/K_B,c≤.13240433/(.54)²<.454062. Also projected squared amplitude ≥.54² times total squared amplitude, not additive (cross term may be signed).
Equivalently normalized overlap p=|M|/(||W^*||₂ sqrt G) gives |W_A,proj|/||W^*|| =p |W_B|/sqrt G. This is exact actual latent static overlap factor and triangular dynamic leg, NOT deriving p from the KL ratio after fitting. Current finite R supports a J·overlap-like mechanism for a specific phase-sensitive quartet; **unpaid** other pair-balanced A quartic words (including direct J²), physical renormalized p_R, signed residual and all history projection. Do not equate this one witness ratio with full ε-leading K_A/K_B or full original KL ratio.

## 1/2. True physical mass stability of BOTH nonzero degrees at R3

ROUND52 original R3 globally contracting physical mass coupling: ||X'−X||_{L4}≤8|δ|/(1−|δ|). For actual A raw quartet W_A, telescope four factors in each of two terms using Hölder 4,4,4,4. With mode caps (.407,.307,.203) plus d4 for perturbed moments,
  |W_A(r+δ)−W_A(r)|≤2 d4 [M_b² M_c+2 M_a M_b M_c+M_a M_b²].
Exact rational at |δ|≤10^-8 gives change≤1.731540373e−8, leaving W_A>1.937538963e−8. Together ROUND52 B mass radius much larger, **both d_A=4,d_B=3 hold for all |δ|≤10^-8** at same R3 g,h. Actual finite-R mass analytic semigroup/functional from ROUND52 also works for degree4 ordered moment (g_i degree3 multiplication paid form domain |X|³). Since actual A c and B c nonzero at r=1, both remain nonzero generically in real r at this R3 and frozen h except union of isolated mass zeros. No such result at R4+ original fixed h or independently critical mass; not a reason to select mass by arrow outcome.

Reproduce `node certify.js` exact BigInt rational Gaussian moments and physical witness coefficients, RESULTS.json. All actual coefficients inherited original exact archived source conditions; no new simulation or data changes. 

**判决**：actual R3 simultaneous true quartic/cubic, staged measurement recovery and hidden projected witness normalization are now closed at original finite BOX conditional level. **Gate D still OPEN**: actual zero-field fixed-drive true ξ critical family or strict exclusion is missing, plus across-scale original frozen KL/independent z, θ and Jp vs J²/singular EPR. Do not rename detector exponents as physical critical exponents; 0 new physical integrations and confirmation sealed.
