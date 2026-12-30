# 夜间并行轮 15：必要隐藏力 >.0356 越过有限 R5 名义值；原全场 EPR 率严格 extensive

**Gate D OPEN。** 真实 regular slow critical slice 的严格必要力方差首次超过原 R5 deep nominal .03553，但 nominal 不是总体或渐近上界，不能宣称第一关通过或无临界点。新增真实 projected square loss、全场非平衡背景率下界、固定五帧条件检测界；零新物理积分，确认数据封存。

## Gate 1 — 不可把真实 sharp-cutoff projected quadratic score 的方差等同于未截断 Q

原 P 保留 |p/R|≤1 的实 Fourier 空间，V=R³。令 E_f 为 ROUND12/14 实际无权稳态或真实 regular slow positive-mass q slice。取 normalized real packet e_x：所有非零 retained Fourier coefficients 等幅 N'^{-1/2}，平移 x 的相位；e_x 与 q 正交。记 F=(I−P)X²，A_R=||(I−P)e_x²||，ψ_x=(I−P)e_x²/A_R。该 e_x 是完全明确的数学平移方向，不是新测量或新物理扰动。

Translation invariance of the actual (also q-weighted) score covariance makes its real Fourier blocks scalar; score along e_x is the average of the single Fourier score variances. Thus no new uniform localized fourth-moment assumption is used. From the existing actual per-mode score upper (272f6906), with h=9|p/R|²,
```
I_e/V≤average[(h+Λ+sqrt((h+Λ)^2+Y/36+(4a²/3)|p/R|²G))/2].
```
In limit average h=5.4, h²=243/7, |p/R|²=.6. Jensen, Λ≤.171,Y≤59.38,G≤.526 gives I_e/V<5.9 eventually in the small-D branch; with Λ≤7.71/6 gives <7 in full unweighted range. For the regular weighted slice the earlier uniform single-mode score transfer is taken at fixed T then R then T→∞. Conditional on the orthogonal coordinates η, the scalar x_e=〈X,e_x〉 has conditional score s_e (f is q-only; q∈η), so average conditional Fisher equals this directional budget.

Given η, 〈ψ_x,F〉 is a quadratic in x_e with leading coefficient A_R, irrespective of the linear and constant coefficients. For scalar density with Fisher I, sup p≤sqrt(I)/2 (integrate derivative from both ends), and the length of the sublevel set of any monic quadratic |x²+b x+c|≤d is at most 2 sqrt(2d), by completing the square. Therefore
```
P(|〈ψ_x,F〉|≤u | η) ≤ min(1,sqrt(2 I(η) u/A_R)),
E[〈ψ_x,F〉²|η] ≥ A_R²/(20 I(η)²).
```
Second line integrates the complementary probability over squared thresholds (upper endpoint A_R²/(4I²)); Jensen over η gives A_R²/(20(E_f I)^2). No Gaussian assumption. Integrating over translations x and applying Parseval yields
```
E_f||F||² ≥ A_R^4/(20(E_f I)^2 max_{|k|>R}|c_k|²),
```
where c_k are the Fourier coefficients of e_0². Indeed normalized packet ψ Fourier weight squared is |c_k|²/A_R² and translation-average of |〈ψ_x,F〉|² is its diagonal weighted Parseval sum. c_k is the ball-overlap count / N', so in the true R→∞ limit
```
c(k)=(4+r)(2−r)^2/16,  r=|k|/R∈[1,2],
max c(k)→5/16=.3125,
A_R²/V→4π∫_1² r² ((4+r)(2−r)^2/16)^2 dr
             = .367298307763... .
```
Lattice-to-continuum uniform convergence follows from unit lattice cubes rescaled by R; spherical boundary layer volume O(1/R) uniformly over translate of second ball. Removal of zero mode changes neither high-convolution numerator nor limiting ratio. Strict outward margins A_R²/V>.367, max c<.313. Thus small-D candidate **E_f||(I−P)X²||²>.0019** eventually, full original unweighted bound >.0013. This is actual nonlinear spectral loss, not Gaussian closure. Numerical margins .0019747 and .0014028 respectively.

Consequently exact B00=Λ²+(Y−E_f||F||²)/36. The old necessary q-only condition becomes Y≥.0019+144Λ³(Λ−D0)/D0². Also tighten actual residual square with mean mode:
```
r0=E_f R_q=2τm−aG,
rX=E_f〈X,R〉,
E_f||R||²≥r0²+(rX−m r0)²/(z−m²).
```
This is Cauchy in the same joint field space after centering X by m e0; nonzero spectral J gives positive denominator. Use jointly with prior Gram lower, adaptive independent affine ramps and actual moment identities. Exact BigInt interval replay: 4096 spectral cells, outward Λ/Y/G quantization 1/16000,1/128,1/4000, all earlier shared trace/dual constraints retained.

| hypothesized actual force D ceiling | verdict | boxes |
|---|---|---:|
|.0348|excluded|680|
|.0350|excluded|746|
|.03553|excluded|1842|
|**.0356**|**excluded**|1976|

Full depth max 42 at .0356; separate affine optimal 175 exclusions. .0358+ attempted but not completed within this round; no verdict. Strict .0356 floor is ~15.95% above original .0307025683 and ~2.89% above last .0346. This **overtakes finite R5 heldout nominal .03553**, but real population variance/large-R risk upper remains the missing evidence; the difference .00007 is also smaller than any validated asymptotic uncertainty currently available. No no-go or criticality statement follows. A true upper below the new floor in any fixed positive-mass standardized q slice would exclude the regular candidate.

## Gate 3 — 实际固定驱动 full EPR rate 严格正且 extensive，无需临界性假设

For original actual stationary drift and current j=b−s/V, full EPR rate Σ=V E||j||². Use full retained skew commutator T_φ=P[K,M_φ]P for scalar field φ, actual curl Db−Db*=−2a T_X in the real Fourier representation. Take φ(X)=clip(X,−200,200) pointwise; bounded Lipschitz, smooth approximations permitted. The actual density IBP (including derivative of T) gives exact
```
E〈j,T_φ s+div T_φ〉 = a E〈T_φ,T_X〉_HS.
```
Here div row i is Σ_j ∂_j(T_φ)ij. Paired real sine/cos completeness implies Σ e_j²=N and Σ |k_j|²e_j²=TrK, hence div T_φ=(N K−TrK)P φ'(X). Therefore ||div T_φ||≤N, and ||T_φ||op≤200 by writing K−I/2, spectral range [0,1]. With actual trace E||s||²≤28.02 V², N/V<4.189, true denominator square root ≤200 sqrt(28.02)V+4.189 V<1065 V.

For X itself, Fourier geometry λ(k)=Σ_{p,p+k retained}(|p+k|²−|p|²)² with scaled wavevectors. For |k|≤1 choose p+k/2 in ball .5; both retained. Inside rescaled ball .49, nearest lattice center distance δ≤.001 for R≥1000, so λ(k)/V≥ |k|²[16π(.49)^5/15−8δ(.49)4π(.49)^3/3]>.09 |k|². This is uniform in k direction, obtained by integrating (|z·k_hat|−δ)_+² on the ball, no field assumptions. Also λ(k)≤N for all relevant Fourier k (eigenvalue differences≤1), including high coefficients of clipped φ. Thus L=E||T_X||_HS²≥.09VG>.03096V using actual G>.344. Clipping error E||φ−X||²≤Q/200² since |X|>200, Q<59.38. Hence
```
E〈T_φ,T_X〉 ≥ L−sqrt(L * 4.189 V *59.38/200²)
             > .55 L > .017 V.
```
Cauchy with true current gives **Σ >2×10^-11 V**, explicit rounded down from a²(.017)²/1065²=2.47665e-11. ROUND12 actual J≤4.207789 already gives Σ<4.208V. Therefore **full true stationary EPR rate is Θ(V)** along the original fixed-drive mass window, regardless of whether a critical point exists. This is a strict background extent result, not actual background-subtracted singular exponent; the current projection is not claimed orthogonal to all high-only currents. If an independently proved clock Tξ~R^z exists, total corr-box/corr-time EPR is Θ(R^(3+z)), so this total cannot be substituted for a soft singular power. The prior soft-labeled and high-only-orthogonal finite projections remain separate.

## Gate 2 / Gate 3 — 固定五帧条件一二阶矩本身能给出真实下界与检测成本

Keep the original shared noisy S, extra noisy Z_C with whitened covariance I, all 5 original frames. P forward, Q reversed; p(s),q(s) are their shared marginals; μ_s,ν_s are *latent* extra conditionals as ROUND14. Define conditional mean difference d=m_μ−m_ν, C=Cov μ+Cov ν+2I (noise accounted twice), u(s)=dᵀC^-1d. By time reversal Δ_C=I_C−I_S equals half of ∫[p D(μ*G||ν*G)+q D(ν*G||μ*G)]. Sym KL≥2 triangular discrimination (pointwise (a−b)log(a/b)≥2(a−b)²/(a+b)). Test the conditional extra using linear statistic centered at midpoint mbar: its sum-of-two-law second moment matrix is C+ddᵀ/2. Optimizing Cauchy and Sherman-Morrison gives exact
```
Δ_C ≥ ∫ min(p(s),q(s)) u(s)/(1+u(s)/2) ds.
```
No subGaussian/tail mgf needed. If actual u≥u0 on shared forward mass p0, Pinsker gives shared overlap≥p0−sqrt(I_S/2), so Δ_C≥(p0−sqrt(I_S/2))_+ u0/(1+u0/2). A strict B lower from true first/second conditional moments can therefore be paired with A transport upper of ROUND14. No actual cross-R moments computed here, no cross-R ordering claim.

For actual known d,C on the event u≥u0, the camera-only test T=1_event (C^-1 d)·(Y_extra−mbar)/sqrt(u(1+u/2)) (and zero at u=0) has conditional means ±sqrt(u)/(2sqrt(1+u/2)), conditional second moments ≤1. u invariant under reversal of s, hence event mass p0 under both P and Q. Test is antisymmetric, mean magnitudes≥p0 sqrt(u0/(1+u0/2))/2. With n **independent** original movies, Chebyshev majority sample-mean sign yields each error ≤4(1+u0/2)/(n p0² u0). This connects an independently certified true conditional moment scale u0∼R^-θ to sufficient independent repetition resource n=O(R^θ) without relying on noisy rare extremes; physical-time cost still multiplies actual independent repetition spacing, not engineering frame assumption. Not applicable to dependent windows without their covariance accounting; actual d,C,u scale, independent physical clock, J² vs Jp remain unpaid.

Three gates OPEN. Main next debt: actual force population asymptotic upper or other direct no-criticality/critical existence proof, now with stronger .0356 target; actual frozen five-frame signed conditional contrast across critical family and independent clock.
