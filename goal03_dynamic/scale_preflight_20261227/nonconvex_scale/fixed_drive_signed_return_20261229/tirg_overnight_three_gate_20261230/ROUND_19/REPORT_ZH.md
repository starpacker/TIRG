# 夜间并行轮 19：最深负质量整个 prescribed 确定性低块 Schur 恢复严格正；原 B/A 的实际大噪声排序定理

**Gate D OPEN。** 原 τ≥−.234、固定 a=.18sqrt3 真实 weighted slow slice，在高 cutoff β=.75 下不仅 q scalar，而是 **高并集完整 active response 后，整个确定性低 Fourier complement 都有 >.010 的 integrated direct restoring**；β=.70 留 >.002。不是 full endogenous response、不是实际临界点排除。第二关得到原 actual interacting finite-R B>A 的可证明大噪声范围，明示它为什么不能直接代替原固定读出 t=1。零物理积分、协议不变。

## Gate 1 — 将真实 full active signed response 推到非零低 Fourier 模

沿 826822c/ROUND17/18，但 f=α(t,ω)e_l 为归一化 real single Fourier low perturbation，k=|l/R|²<β²，E||f||²=1。α 允许 deterministic 时间形状或已证 actual regular slow q-only/spatial-symmetry-invariant 标签权重；背景场仍是同一真实 weighted original path，translation and cubic/inversion symmetry preserved。消去完整 H={|κ|≥β}，A=Db，B=P_H X² f/6，D_a=P_H A_a* f，χ=T*(B−D_a), v=f−χ；高 adjoint exact
```
−∂t χ+C_H χ=P_H X²v/6−P_H A_a* v.
M_f=−〈v,A f〉=9k+τ+e,
e=〈fX,Xv〉/6−2aU, U=〈v DX,Df〉, y=e+2aU.
```
注意非零 low f 有 direct active derivative，本轮完整保留。Test χ 和 Kχ；记 P0=||Xv||²=6p², Q0=||v DX||², x²=||C_H^.5 χ||², d0,dK 为非负 terminal/initial fees。得到
```
y=P0/6+x²+d0+2a〈v DX,Dχ〉,
Q0=||D(Xv)||²−P0+6(1−k)y +6(dK−d0)
     −6||(I−K)^.5 C_H^.5 χ||²
     −12a〈v DX,D(I−K)χ〉.
```
第二式中 〈Kf,X²v〉=6k y，正是区别于 constant mode 的项。设 z_w=〈fX,(4−K)^−1 fX〉（fX support≤1+sqrt k<2），Cauchy weighted Gram 
||D(Xv)||²≤4P0−36 y²/z_w。经原同一 high active square completion：
```
(1−6a²δ²) Q0 ≤3P0+6(1−k)y−36y²/z_w.
```
where d=9−t/β², δ²=(1−β²)/d,k2=24a²/[d−6a²(1−β²)], t=−τ. Thus actual
```
y≥p²+x²−sqrt(k2) x sqrt(3p²+(1−k)y−6y²/z_w).
```
For θ>3 k2/4, θ<1, ell=k2/(4θ), use Young and P0≥36y²/z:
```
[1+ell(1−k)]y ≥ (1−θ)x²+[ (1−3ell)6/z+6ell/z_w ] y²,
x² ≥ κ (z−6y)²/Y_f, κ=9β²−t,
Y_f=E||P_H(f X²)||².
```
y>0 since otherwise both actual p,x=0 would contradict z=E||X f||²>0. Actual ||X f||² expectation z by translation invariance. The x lower uses 〈χ,f X²〉=z−6y. For z−6y≥0 as in prior q certificates.

### Smaller k∈[0,.05]: true shifted weighted Gram and active low-input exact bound

E α² X_p conj(X_q) diagonal by translations; real cos/sin f gives half sum of ±l shifts for nonzero l. Write u=|p/R|²≤1, d_p=2(p/R)·(l/R), A=4−u−k. Averaged shifted inverse weight
```
A/(A²−d_p²) −1/(4−u)
 = (kA+d_p²)/[(4−u)(A²−d_p²)] ≤ .32 k   (k≤.05).
```
Numerator≤8k, denominator≥3[(2.95)^2−.2]=25.5075. Together 1/(4−u)≤1/4+u/12, get z_w≤z/4+G/12+.32 k z. This is actual covariance-weighted shift, no smooth-cutoff replacement. Since f has no high charge, note
```
Y_f=E||P_H[f(X²−z)]||² ≤ Y,
Y_f ≤ [4 A_grad+kY]/β²,
```
where derivative cross term in E||D[f(X²−z)]||² vanishes by translation invariance (spatial mean derivative zero). Actual ROUND12/17 A_grad caps, actual spectral j,g lower, z,Q,m,Λ range all as before.

Crucially **active low input U is not discarded**. E〈fDX,Df〉=0 by spatial translations and invariant label, so U=−〈χ,DX·Df〉. By translation/cubic symmetry E||DX·Df||²=kG/3 and high kinetic C_H≥κ:
```
|2a U|≤2a sqrt(kG/(3κ)) x,
M_f=y+9k−t−2a U ≥ y−t−γ x², γ=a² G/(27κ).
```
Last line completes square against 9k. If M_f≤margin and use actual energy y upper for x², we get
```
y≤ (t+margin)/(1−γ(1+ell)/(1−θ))
```
whenever denominator positive. Then necessary inequality reduces to the same signed scalar minimum in y, with above corrected BB, shifted Y_f and emax=ymax. BigInt interval exact, θ fixed rational candidate grid, k≤.05 uses upper k in source/zw, lower estimate of 1−k only relaxed to 1 in LHS. No hidden deterministic external mode chosen from favorable observed data.

|High union β| k range|assumed M_f ceiling| verdict |
|---|---|---:|---|
|.80|[0,.05]|.002|excluded|
|.75|[0,.05]|**.010**|**excluded** (249 boxes, min exact gap .000078982)|
|.73|[0,.05]|.002|excluded|
|.70|[0,.05]|**.002**|**excluded** (271 boxes, min gap .000113238)|
|.68|[0,.05]|.002|not excluded|
Complete log including extra tests saved.

### Remaining deterministic modes k∈[.05,β²)

Now no small-k expansion needed. Use z_w≤z/[4−(1+β)²] since fX support≤1+β, and complete the square in y:
```
(1−6a²δ²)Q0≤3P0+ z_w(1−k)^2/4 .
```
In the original e identity combine Dχ and Df (orthogonal high/low):
e≥p²+x²−sqrt(k2) sqrt(x²+d k) sqrt(3p²+c), c=z_w(1−k)²/24.
Young θ=1/4, ell=k2, yields M_f≥9(1−θ)k−t−ell c (nonnegative p,x terms since 3ell<1). Evaluating exact worst at k lower .05, z upper7.71, t upper .234, (1−k)² upper .95², β fixed:
```
M_f ≥ 9(.75)(.05)−.234−k2_max*7.71*.95²/[24(4−(1+β)²)]
```
β=.70 lower .029418789; β=.73 .0224747579; β=.75 .0168813249. Rational arithmetic assertions in companion script.

**Consequently β=.75 full deterministic low complement including q and every real retained low Fourier wave has actual integrated complete-high direct restoring margin >.010 in the deepest mass window. β=.70 margin >.002.** For deterministic time-dependent multi-mode low fields, expected quadratic response kernel is diagonal in Fourier charges by translation invariance; inversion kills cos/sin mixing (actual measure and weight invariant). Sum the modewise integrated bounds; no need stationarity of response coefficients individually. This covers arbitrary prescribed time histories in these deterministic low directions with original true high active tangent included and same boundary convention. High H itself has prior uniform metric contraction. This rules out a **mode-by-mode or deterministic averaged high-Schur linear instability** in this precise comparison. It does NOT bound the random low history response coupled to actual microscopic background: averaging and inversion of its random dynamical operator need not commute, off-diagonal instantaneous scattering remains. In particular genuine first-gate no-go still requires the endogenous response/critical high composite population bound of ROUND16/18. No claim that actual critical norm or clock follows from this deterministic positivity.

## Gate 2 — actual interacting fixed drive B>A in the mathematical sufficiently-large common detector noise regime

At each fixed finite R and any actual physical lag h>0 outside the discrete B cubic zeros of ROUND17, take original latent 5-frame vectors U_A,U_B whitened by original per-channel detector covariance. In analysis only, replace Gaussian noise variance by common t and rescale observation by sqrt t: Y=ε U_C+G, ε=t^−1/2. No camera protocol change or physical run; original actual experiment remains t=1. Forward/reversed latent distributions P,Q. 
- All degree-1 moments zero (nonzero charge). Degree-2 time-odd coefficients also exactly zero: different charges covariance zero; same real mode stationary autocorrelation even, cos/sin cross killed by spatial inversion (time separation arbitrary).
- A signed charge set has no three-wave zero-sum relation, including repetitions. Therefore every cubic expectation in A vanishes at arbitrary frame times. 
- B true actual protected mixed cubic time-odd contrast Δ_R(h) nonzero at this generic lag; hence degree-3 moment difference tensor nonzero in B. This uses full active interacting stationary law, no weak-drive assumption.

At fixed R, true latent vector has positive exponential quadratic moment by actual quartic Lyapunov (ROUND17, finite number of frames via Hölder). Relative to standard φ, mixture likelihood p_ε/φ=E exp(ε y·U−ε²||U||²/2); orthogonal Hermite expansion
```
||p_ε/φ−q_ε/φ||²_{L²(φ)}
 = Σ_d ε^(2d) Σ_{|α|=d} (E_P U^α−E_Q U^α)²/α!.
```
Analytic and convergent near ε=0: integrate two kernels using E exp(ε² U·U') finite, or orthogonal Hermite generating identity. Both ratios close to1 uniformly on central |y|≤ε^-1/4 by exponential moments and E U=0. Global lower q_ε/φ≥exp(−ε²E_Q||U||²/2) by Jensen; global upper ≤C exp(C ε²||y||²). Gaussian tail outside the central region is superpolynomial for the squared contrast. Relative-entropy integrand P log(P/Q)−P+Q is (1/2+o(1))(P−Q)² on central, bounded above by (P−Q)²/Q elsewhere. Therefore true D equals (1/2+o(1)) times the squared Hermite leading contrast. 
Consequently at fixed actual R and generic h,
```
I_B(t) = (1/2) b_{3,R}(h)^2 t^-3 (1+o(1)), b3>0,
I_A(t) = O(t^-4),
I_B(t)>I_A(t) for all sufficiently large common t.
```
Here b3²=Σ_{|α|=3}(Δ moment)^2/α!. This is an actual finite-R **strict ordering in a proven mathematical detector regime** across the same two latent cameras, not weak linear response or a synthetic process. It does not guarantee t=1 or h=.004R², nor a uniform t threshold over R. The existing actual conditional R3 t=1 result remains the only original fixed-box ordering acceptance. 

## Gate 3 — detector attenuation versus physical critical scaling

The two orders 3 and 4 above are a physically verified *detector* noise-power distinction for generic h, independent of assumed Jp renormalization. Under actual normalized critical movie regular moments, if ε_R∼R^-η/2 and b_{3,R} normalized cubic coefficient decays slowly enough that ε_R²/b_{3,R}²→0 (plus uniform Hermite tail control), then true fixed raw detector would indeed satisfy B>A. However if actual fixed h_R cubic transport coefficient tends to zero faster, higher-order common J² or spectral aliasing can dominate; the finite-R analytic result alone cannot pass Gate D. The deterministic high-Schur positivity proved above also warns against inferring actual clock z from an averaged deterministic low response: genuine random/history-dependent inversion would need separate proof. All three original gates remain OPEN.

No new integration, no experimental noise/frame/mass change, no confirmation access. Next target actual endogenous low response (rather than further deterministic modewise stability alone), actual fixed-frame cubic leading coefficient uniform to critical scales, and independently measured or derived physical z.
