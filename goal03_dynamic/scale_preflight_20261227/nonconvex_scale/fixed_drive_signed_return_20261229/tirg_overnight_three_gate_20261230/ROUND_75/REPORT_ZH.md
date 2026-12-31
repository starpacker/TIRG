# R75 — 独立校准路线全 Fourier 实际静态再审计：反场抵消与独立非首壳软化，及有限尺寸误判反例

2026-12-31 10:54 Shanghai. Original Gate D OPEN. This round reanalyzes **only the six already authorized unordered full-field static development roots of the separate conjugate-field calibrated R3/R4/R5 branch**. All six exact SHA256 checks matched the existing published archive manifests. No new acquisition or physical integration, no use of chronology/time-odd data, no R6 or confirmation. The archives are finite-step and finite-burn diagnostic roots, not the independent static acceptance roots (the latter only retain q/first shell, see prior R72). This distinction matters.

## 1. Actual calibrated uniform-force balance independently recovered from the full fields

Using the original Fourier ordering, physical \(X=X_{\rm eng}/\sqrt R\), \(V=R^3\), wave radius \(\kappa=|n|/R\), calculate \(G=\sum\kappa^2 |X_n|^2\) directly and \(\int X^3\) by the exact finite-band spatial FFT cube on a grid of at least \(4R+1\) (no aliasing of the zero Fourier coefficient). No nonlinear model evolved. This yields the same physical source convention \(a=.18\sqrt3\), \(F=H_{\rm eff}/R^{5/2}\), \(\tau=r_{\rm eff}/R^2\) as R74. All eight independent chains per size, each 150 unordered states per level; raw data not re-uploaded.

|R|fine \(aE G\)|frozen F|\(F+aE G\)|overall mean-force residual|
|---:|---:|---:|---:|---:|
|3|.14526260|−.14753152|−.00226892|+.005419|
|4|.13216955|−.12874424|+.00342531|+.007166|
|5|.13811564|−.13782643|+.00028921|+.007587|

Here overall residual is \(F+aEG-\tau E q-E\int X^3/18\), which would be zero in the exact stationary continuous population. Residuals ~.005–.008 and q-normalized mean [−.0788,−.0807,−.2551] explicitly warn of finite-burn/step effects. The source agrees with the actual opposing calibrated field within a few percent in these **same** separately calibrated samples (stronger than R74's cross-protocol scale comparison). This does not prove the critical conjugate field or exact cancellation of every odd contribution. The fields were set by independent static means/length, never an arrow objective.

## 2. Actual non-first-shell softening independent of the original calibration target

Original field calibration only used q and the first shell. From the full previously saved static fields, evaluate physical nonzero-mode connected structure factor \(P_R(\kappa)=R^2 E|X_{{\rm eng},n}|^2\). Translation invariance enforces zero population mean for every nonzero n; no sample mean subtraction of individual modes. Average all shell modes, with independent roots and chain deletion as descriptive variation (no assumption mode or snapshot independence).

Fit \(P_R^{-1}(\kappa)\approx A_R+B_R\,9\kappa^2\) as a descriptive inverse-power intercept, **excluding q and first shell at every R** and using the **same fixed physical radial band [.4,1]**. Its intercept is not the measured true critical renormalized mass; it is a check against a purely finite-box low-mode artifact.

|R|fixed physical band intercept \(A_R\)|slope \(B_R\)|\(R^2 A_R\)|single-chain delete range of intercept|
|---:|---:|---:|---:|---:|
|3|.33131939|.9981211|2.981874|[.305335,.355692]|
|4|.17488662|1.0045941|2.798186|[.150401,.192109]|
|5|.10695891|1.0010379|2.673973|[.090028,.127163]|

Both independent root intercepts are positive at each size; their pairs are R3 (.38837,.27631), R4 (.13947,.20932), R5 (.07344,.13996). A narrower common fixed band [.4,.8] gives intercept .34637/.21870/.14713, decreasing consistently. All bands and exact shell averages are retained. The nominal first-shell physical connected power itself grows .731026→1.422520→2.161257 and q susceptibility 2.915252→5.589229→9.517559, but these are diagnostic roots, not independent acceptance. This is an actual non-first-shell softening signal and near-constant \(R^2 A_R\), stronger evidence than the tuned ξ/L target alone. It still does not rule out a crossover at larger size, or establish unbounded true connected correlation length.

Zero-mode centered Binder \(1-E(q-\bar q)^4/[3(E(q-\bar q)^2)^2]\) is .0383/.1711/.0679, fluctuating and not steadily converging or a Binder crossing; root pairs and leave-one intervals in the derived summary. The near-Gaussian inverse-spectrum fits do not demonstrate the interacting three-dimensional fixed-point exponents. Do not promote these finite diagnostic roots into exact static acceptance or adjust field/mass from their moments.

## 3. A rigorous inverse-inference counterexample: even ξ/L and low-camera clocks at every size are not by themselves a local critical limit

Consider a mathematical (not M1) counterexample to the attempted inference. On a torus of physical length proportional to R let a genuinely *massive* stationary field have a fixed, integrable local-space covariance in the infinite-volume limit. Add independent properly real Hermitian Gaussian Fourier modes for \(|n|\le J_R=\lfloor R^\alpha\rfloor\), \(0<\alpha<1\), with physical variance
$$ S_{\rm add}(n)=\frac{R^{-1}}{m_0+9|n|^2},\qquad m_0=9/(2\pi\cdot0.28)^2, $$
and independent OU clocks \(R^2/(m_0+9|n|^2)\). Then at every fixed n the added physical susceptibility is \(R^2/(m_0+9|n|^2)\), the first-shell length ratio tends exactly .28 and measured low-shell clocks grow like R², while the massive background contributes \(O(1)\) physical power at these modes. The conclusion extends to a polynomially growing low band. Yet the entire added field variance at any spatial point is
$$\sum_{|n|\le J_R} S_{\rm add}(n)=O(J_R/R)\longrightarrow0.$$
At every finite set of fixed physical spacetime points the added field disappears in \(L^2\). The infinite-volume local dynamics and covariance are those of the original massive field. Thus simultaneous \(n\) fixed/R growing limits, even with the desired scaling for a growing low block, do **not logically establish an actual local critical thermodynamic limit** in the absence of further locality/generator control. This construction is explicitly not a counterexample to the actual M1 SDE.

A useful independent criterion is to demonstrate increasing correlation lengths along a parameter sequence **with finite-size convergence at fixed physical controls**, and test the small-physical-wave-number spectrum with the thermodynamic limit taken first. Under appropriate local convergence, a diverging limiting nonzero-wave-number structure factor as \(\kappa\downarrow0\) excludes a uniformly integrable connected covariance. A uniform global-phase-mixture contribution only at zero wave number cannot account for diverging nonzero structure factor. Multiple L/ξ sizes required by the original roadmap are essential, not an optional extra. The existing common *fixed physical band* [0.4,1] audit is a real additional datum, but R≤5 and high-band fits cannot settle that limit.

## 4. Implication for the actual research decision

R72 established independent finite-step R3–R6 matching (R6 once frozen holdout), R73 identified opposite-field softening of the original diagnostics, R74 and this round show quantitative force scale and actual non-first-shell spectral softening on the separately calibrated branch. This makes it a concrete continuation candidate if the original zero-field protocol cannot be closed. It has not proved a true critical endpoint or fixed-point identification. Do not conflate original zero-field with independent field/mass calibration, do not open new physics, and do not represent the finite matched trajectory or the mathematical counterexample as a Gate D proof. Gate D remains OPEN.

Reproduce on the six exact already authorized unordered snapshot NPZ files using `python audit.py <raw-dir>`. SHA256s are checked before all computations; output includes both resolutions, both root aggregates, all shell averages, fixed band fits and leave-one ranges. Compact JSON drops root-specific full shell tables only; recomputation gives them. No raw snapshots committed.
