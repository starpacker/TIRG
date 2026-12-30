# 夜间并行轮 51：原 R3 固定驱动/固定帧距真实 B 三次系数认证；20% 加噪仍严格排序

**Gate D OPEN。** 0 新物理积分。重读原 protected finite-gap bridge，终于将 ROUND50 generic-lag condition 落实到**原真实 R3 固定 g=.02,h=.004、H=0**的 conditional physical certificate。给出真实 whitened 三次 Hermite leading coefficient >25.72、非零弱探测有限区间（严格但极保守），并用原已认证 B 读出的分阶 noise prices 证明 **原 detector 方差数学增加 0–20% 时 I_A<I_B 仍成立**。不是改变实际 detector，不增加实验，不声明所有噪声幅度或 R 均有排序；真正临界族仍待证明。此前所有 archived density/statistical/numerical premises 保留。

## 2. Actual original R3 B cubic, fixed h, fixed nonzero g

直接核验原 [fn_field_R3_B_fixed_drive_bridge/REPORT_ZH.md](https://github.com/starpacker/TIRG/blob/08633e79448ad0bb4375cd9f7e175d2e8c606450/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_R3_B_fixed_drive_bridge/REPORT_ZH.md) 与其 LEDGER/check_triple。原 engineering R3 r=u=1,H=0,g=.02,123 real Fourier modes; B triad k=(1,0,0),(1,1,0),(-2,-1,0), h=.004. Define W_i=Re E[g_i(0) f_i(h)−f_i(0)g_i(h)] with f_i=X_{k_i},g_i=X_{k_j}X_{k_l}. This is **pure degree3 true latent ordered moment**, independent centered Gaussian detector noise preserves it (three distinct modes). Prior exact bridge derives ΣW=Re E[Δ_1 Δ_2 Δ_3] and bounds it using actual stationary moment comparison, true tangent contraction and directional Malliavin prices; independently protected rows certify:
  t·W ≥ L1=.004 × .004017864638848425287659,
  v·W ≥ L2=.000011508098131048195,
  t=(63861/67435,197922/337175,−166227/337175),
  v_i=h w_i/I_i, w=(−.115,−.195,−.92), u_i=(12,21,48),
  I_i=(e^(−u_i h)−e^(−(81−u_i)h))/(81−2u_i).
Triple row gives actual fixed-drive c-leg interval
  W_c∈[−2.1305918825×10^−5, −4.985072388×10^−6].
No inference from weak-g slope, no small-h extrapolation. This is the exact previously missing factual premise from ROUND50: **actual B original fixed-frame cubic difference nonzero at R3**, subject to inherited conditional premises. Thus d_B=3 and d_A≥4 (neutral charges/stationarity/inversion). No corresponding actual d_B=3 proof across critical R.

## 2. Exact directional combination and full five-frame leading coefficient

Original detector circular complex variances (only sensor design copied from calibration, not physical calibration data):
  ν_a=.0007476619160650642,
  ν_b=.00043839161449976796,
  ν_c=.0002236587457687685.
Source [frozen detector covariance & provenance](https://github.com/starpacker/TIRG/blob/08633e79448ad0bb4375cd9f7e175d2e8c606450/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_actual_low_path_KL_tail_unwhitened/FROZEN_SHARED_DETECTOR_PROVENANCE.md). Each quadrature has variance ν_i/2 in same raw Fourier normalization as W; whiten to unit per-real noise. For any adjacent edge e=0,1,2,3 and one singled leg i at the later endpoint, use polynomial T^F_{i,e}=Re(z_j(e) z_l(e) z_i(e+1)) in whitened coordinates (leg3 conjugated as required by charge). Reverse placement T^R_{i,e} similarly. These are pure Gaussian degree3, expanding in four signed real monomials, ||T||²_γ=4. Actual forward-minus-reverse expectation difference at leading degree3 is ± W_i/s, s²=ν_aν_bν_c/8. Stationarity identical across all four adjacent pairs.

**All 24 tests (3 legs ×4 edges ×2 placements) are Gaussian orthogonal** because each uses a distinct set of frame-mode slots, hence at least one independent centered unused slot in each cross product. This is orthogonality of standard detector-noise Hermite test functions, NOT independence of physical time samples. Bessel on true leading likelihood difference P_{B,3}=L^+_3−L^-_3:
  ||P_{B,3}||²_γ ≥16 Σ_i W_i²/(ν_aν_bν_c).
Consequently leading full B KL and conditional extra Δ_B coefficient K_B=||P_{B,3}||²/2 satisfies
  **K_B ≥8 Σ_i W_i²/(ν_aν_bν_c).**
Using only c-leg lower gives >2.7119. Stronger fixed dual combination θ=3/4 of protected rows:
  Σ W²≥(L1+θ L2)²/||t+θ v||².
Outward rational alternating 12/13-degree brackets for exponent arguments below 1, exact ν decimals, directed maximal denominator at interval endpoints. `certify.js` gives exact rational K_B>**25.72** (display 25.72326878). Even a fixed rational vector λ rounded to 10^-12 of t+θv gives K_witness>25.72 (25.72326253): error ≤3×10^-12 in contrast using archived true |W_i|≤1 (individual field 2/4 moments <1), fully paid. No optimization on observed outcomes or new data. This lower is for original full five-frame degree3 *leading coefficient at weak detector amplitude*, not KL value at original amplitude1.

By ROUND46/R50 global analytic likelihood convergence and exact conditional extra formula:
 **I_B(ε) = K_B ε^6+o(ε^6), Δ_B(ε)=K_B ε^6+o(ε^6), K_B>25.72; I_A(ε)=O(ε^8)**,
for weakening original detector uniformly by mathematical amplitude ε→0 at fixed original R3,h,g. Original ε=1 high SNR; do not insert it into leading expansion. This is now actual fixed-frame observable selection, not just generic lag. More generally ROUND50 anisotropic cone 0<α<1.5β now applies at actual frozen R3: extra Δ_A=oΔ_B for (η,ε)=(δ^α,δ^β) as δ→0. Independent detection scaling at fixed R3 high noise follows d_B=3 vs d_A≥4, not physical critical exponent; actual field amplitude and lag across unknown critical family still missing.

## 2. Explicit finite weak-detector radius with certified upper A and lower B

We can avoid only using asymptotic notation. Use actual original stationary Gaussian comparison of bridge archive, centered zero mode irrelevant to observed nonzero modes: q=(11.974,20.974,47.974), true density L² radius σ=.4251917227372341<.426. Under comparator, each observed complex mode E|X_k|²=1/q_k. For whitened movie Z, using time Jensen over five frames (not independent) and Cauchy actual density:
  M_λ=E exp(λ||Z||²) ≤sqrt(1+σ²) Π_{k=1}^3 (1−20λ/(q_kν_k))^(-1/2),
within positive denominators. Also E||Z||²≤10(1+σ)Σ (qν)^−1<5000. Exact code verifies M_{r²/2}²<2.864 for r=1/64, so analytic circle L² norm <2 for both true movie likelihoods. Jensen lower c≥1−2500ε²≥.5 for ε≤1/128.

For the fixed polynomial T=Σ λ_i Σ_edges(T^F−T^R), code expands all 96 distinct real monomials and computes exact Gaussian fourth moment by degree6 square and parity grouping (4510 terms,14818 nonzero parity-pair tests):
  E_γ T⁴/(E_γ T²)^2 <5.479, sqrt<3.
For unit norm T, true attenuated p,q L² norms≤2 imply E_{P,Q} T²≤6. Mean forward-reverse contrast squared ≥2 K_witness ε^6, >51.44 ε^6. Hellinger–Cauchy D≥(mean difference)^2/[2(E_P T²+E_Q T²)]:
  **I_B(ε) ≥ (K_witness/12) ε^6 >2.1436 ε^6.**
All physical premise and inequalities same as archived comparison. Simple Cauchy analytic A remainder (first degrees below4 zero) gives I_A≤128·64^8 ε^8; already strict I_A<I_B for ε≤3×10^-9 (A/B upper<.152).

### Improved A bound leveraging the already certified ORIGINAL A KL upper and Mehler projection

At actual ε=1 original A conditional upper I_A(1)≤.000050166841455940633973<.000050167, prior [94ecc4c3 terminal](https://github.com/starpacker/TIRG/blob/94ecc4c3c5a873cb8700468b95049cd94d91d687/goal03_dynamic/steady_order_20261227/tirg-direct-rank-20261227/TERMINAL_REPORT_ZH.md). Mathematical attenuation Y_ε=ε Y_1+sqrt(1−ε²)G' produces exact weakened detector law. Relative standard Gaussian Mehler K_r(y,x) has L²_y norm²
  ||K_r(·,x)||²=(1−r⁴)^(-m/2) exp[r²||x||²/(1+r²)], m=30 real movie dimension.
Using Hermite degree≥4 projection and semigroup contraction:
  ||Π_≥4 K_ε(·,x)||₂ ≤ (ε/r)^4 ||K_r(·,x)||₂, ε≤r.
All lower moments of P1−Q1 vanish for A by actual symmetry; apply Minkowski & Hellinger Cauchy to signed P1−Q1:
  ||p_ε−q_ε||²_{2,γ}≤4 I_A(1)(ε/r)^8 E_{P1}||K_r(·,Y1)||₂²,
since reversal permutation preserves Mehler norm. This is stronger than naïve analytic tail. For r=1/56, λ0=1/3137, actual Y1=Z+G, E exp(λ0||Y1||²)=(1−2λ0)^(-15) M_{1/3135}. Exact rational bound on squared E Mehler norm² <33.757<49, so E<7. Therefore
  **I_A(ε)≤56·.000050167·56^8 ε^8 = 271712972705.085… ε^8.**
With B bound above code verifies strict I_A<I_B on **0<ε≤1.9×10^-6**, A/B upper .457587. Radius is deliberately very conservative and extremely high detector noise; it is mathematical proof of a nonempty finite interval, not a practical sensor operating claim. Does NOT assert ordering for intermediate amplitudes between below interval and original neighborhood below.

## 2. Nontrivial exact robustness near ORIGINAL detector: all variance multipliers 1≤t≤1.20

Separately use *existing* actual protected B witness O (average of four cubic edges with v_i weights) and archived noise moment decomposition, not weak expansion. [original density_tri_sharp/PROOF.md](https://github.com/starpacker/TIRG/blob/08633e79448ad0bb4375cd9f7e175d2e8c606450/goal03_dynamic/density_tri_sharp/PROOF.md) proves under same original conditions:
  E_P O≥L=.000011508098131048195,
  E_P O²≤M=.000005221195113619266.
O exactly antisymmetric under reversal of five frames. Original independent centered circular detector, monomials each use 3 distinct legs/time slots. Under uniform noise variance multiplier t≥1, mean unchanged. Conditional on physical path, group polynomial terms by exact noise slots (original [sensor.py](https://github.com/starpacker/TIRG/blob/08633e79448ad0bb4375cd9f7e175d2e8c606450/goal03_dynamic/density_tri_variance/sensor.py)); different noise subsets orthogonal due independent centered noises; degree-k grouped square cost nonnegative scales t^k. Original [sensor.json](https://github.com/starpacker/TIRG/blob/08633e79448ad0bb4375cd9f7e175d2e8c606450/goal03_dynamic/density_tri_variance/sensor.json) directed upper each (upper.py uses out=ceil):
  N1=.000000274204671912634,
  N2=.000000004574258800880,
  N3=.000000000022736571934.
Hence M(t)=M+Σ_{k=1}^3(t^k−1)N_k exact safe upper for actual new mathematical noise second moment (no need assume original M tight). Mixture posterior Jensen or symmetric KL Hellinger-Cauchy using O antisym gives **I_B(t)≥2 L²/M(t)** (even simpler than archived positive-series stronger lower). On A, adding independent Gaussian noise is data processing hence (I_A(t)≤ I_A(1)≤.000050166841455940633973).
At t=6/5 code certifies strict:
  B lower 0.00005018366227630788 nat,
  A upper 0.000050166841455940633973,
  gap **>1.68208×10^-8 nat**.
M(t) increasing, so for entire **1≤t≤1.20 original-noise variance multiplier** strict IA<IB follows; equivalently ε=1/sqrt(t)∈[.91287…,1]. This is a useful sizable rigorous one-sided robustness interval around actual detector, stronger than ROUND50 existential tiny neighborhood. All calculations are from existing actual original certificates, no different observations purchased, no h/r/u changes. It says nothing about all intermediate ε∈(1.9e−6,.91287), and does not claim same-box conditional statistical premises strengthened. Original A/B shared detector noise scale matched; multiplying all variances is purely mathematical DPI comparator. No new actual measurements or confirmation.

## Status

The actual original R3 pure cubic coefficient is now explicitly recovered and strengthened by five-frame orthogonal tests; two rigorous detector-strength intervals certify conditional A<B for the same finite BOX physical system. This is meaningful physical observation-mechanism evidence at the original fixed drive/lag, beyond abstract generic-lag result. **Gate D still OPEN:** R3 is not a genuine independently verified critical scaling family; need true original zero-field ξ divergence or exclusion, same-family fixed detector/lag nonzero B cubic and A actual leading dynamics, independent z, θ and Jp vs J²/singular EPR. Do not silently replace frozen detector by a different noise, or treat ε exponents as θ. Zero new physical integration, no Phase04, no confirmation access.

Reproduce `node certify.js` exact BigInt rational arithmetic; RESULTS.json contains directed fractions for the protected dual, fixed witness polynomial fourth moment, Gaussian analytic/Mehler bounds and near-original degree-specific noise interval. All upstream actual certificates explicitly linked; no synthetic data involved in this round.
