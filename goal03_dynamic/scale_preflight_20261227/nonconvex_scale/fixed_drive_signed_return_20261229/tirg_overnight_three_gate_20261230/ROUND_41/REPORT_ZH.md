# 夜间并行轮 41：原实际总体平均场 −2.11<m<2.38；low cube 真实正生成场与小低背景 entropy obstruction

**Gate D OPEN。** 原连续 3D zero field fixed-drive、sharp cutoff、原 A/B 相机及协议不变；0 新 physical integration。本轮从原完整无条件 stationary law 的真实 moment/mean equations 得到 strict m envelope；将第40轮 high reference 的 positive even field 严格迁移到数学 low CUBE；把小低扰动从 sup 范数加强到 spatial L4（包括随机可选 histories）。由此给出真正 zero-centered critical candidate 若 remaining low local field vanishes 所需的 extensive entropy obstruction；不假设实际中间波背景 vanishes。

## 1. Actual full stationary mean field bound

设 t=−τ∈[0,.234], m=E q=E∫X, z=E∫X², Q=E∫X⁴, G=E∫|DX|², A=E∫X²|DX|². ROUND12/15 true full unweighted stationary caps eventual R: z≤7.71,Q≤59.38,A≤4.81,G>.344,n<4.189.
Original radial & mean stationarity:
  9G=n+t_actual z−Q/18+a E∫X|DX|²,
  E∫X³=18(aG+t_actual m).
Cauchy over true joint probability×space |E X³−m z|≤sqrt[(z−m²)(Q−z²)]. True ROUND12 square gives
  A≤[(2t/9)Q+(2/3)n z−(5a²/9)G²]/(6−9a²).
Use G0=.344 and A upper; since −9G+a√(A G) decreases for G≥G0, necessity
  Q≤18[n+t z−9G0+a√(A G0)].
Quadratic root of radial inequality gives
  G≤[a√A+sqrt(a² A+36(n+t z−Q/18))]²/324.
For m≥m0>sqrt(18t), necessary
  m(z−18t)−sqrt[(z−m²)(Q−z²)]−18aG≤0.
LHS increasing in m on feasible z≥m², so m0 checks all larger m. For m≤−m0, analogous
  |m|(z−18t)−sqrt[(z−m²)(Q−z²)]+18aG≤0 .
Exact outward fixed integer arithmetic scale10^9 over z,Q rectangles width .002,.01; use A upper from zhi,Qhi, G0; Qmax radial cut; quadratic G upper; a upper .31177, lower .31176. Replay with node certify_mean.js. Results:
| τ lower | excluded mean | strict gap |
|---|---:|---:|
|−.234|m≥2.38|.031135937|
|−.234|m≤−2.11|.090377296|
|−.20|m≥2.30|.508125294|
|−.175|m≥2.20|.239236165|
|−.15625|m≥2.16|.559590368|
m≥2.37 and m≤−2.10 in deepest window not certified; failed attempts retained in MEAN_RESULTS.jsonl. Hence **−2.11<m<2.38** eventual actual full stationary law. No claim mean sign or criticality. This bound covers all limiting actual m in the β=.30 cube reference below.

## 1. Strict actual clamped field for low CUBE (same original P)

Mathematical L={|k_i/R|≤β}, H=original ball minus cube; β≤.30 keeps low cube inside ball. Cube L4 projector uniform via ROUND26 1D interval tensor proof, so actual low ell inherits aggregate Q moments. H subset of spherical high β, original P unchanged. ROUND40 weighted common metric trust-region and BL forcing/variance bounds (sphere upper valid for subset) transfer. Only passive gradient lower changes:
  n_H^lower=4π/3−8β³ instead of spherical;
  (1/V)Σ_H 1/k_p≤4π(1−β), k_p=physical radius²;
  G_Y^lower = n_H^lower/[9+(q²+σ0²)/6 · 4π(1−β)/n_H^lower].
Actual convex passive score Jensen gives this lower from homogeneous E X²≤q²+σ0². Same exact integer grid, all original active/BL/trust constraints and dual cubic bounds. Code certify_cube_metric.js, CUBE_RESULTS.jsonl:
| β | |q| max | strict source lower B_a−B_0 |
|---:|---:|---:|
|.218|0|>.00553|
|.22|0|>.01212|
|.22|.3|>.00767|
|.224|.5|>.01212|
|.23|.7|>.01575|
|.24|1.0|>.01907|
|.25|1.3|>.01798|
|.26|1.5|>.01983|
|.28|1.9|>.01756|
|.30|2.4|>.01180|
All proved strict. Passive B_0(q) odd by inversion ⇒ B_a(q)+B_a(−q)≥2 c for each interval. Cube high contraction positive even at β=.218, and actual high T2/LSI valid (constants adjusted from β=.35). Original conditional reference ROUND26 now matched to positive even field, instead of relying on spherical projection not bounded L4.

## 1. Small prescribed low background: actual high metric retains quartic control in metric coordinates

Fix bounded homogeneous q and prescribed low zero-mean Z(t,x), ||Z||₄≤ε, no uniform sup bound. Same-noise high y^Z vs homogeneous y_q, w=y^Z−y_q, v=Mw with original common metric M=(I−sK)^−1,s=.24. Key spatial inequality (physical band ≤1):
  <w,v³>=∫ v⁴−3s∫ v²|Dv|² ≥(1−3s)||v||₄⁴,
because radius-2 product bound ||D(v²)||²≤4||v²||². Cauchy ⇒ **||wv||₂≥(1−3s)||v||₄²**.
Original exact common metric secant retains (1−4s)/6∫_0^1||[X_base+θ w]v||² dθ ≥(1−4s)/72||wv||²≥c||v||₄⁴, plus linear κ>0. This supplies quartic absorption of complement forcing in metric direction, not an unproved original Euclidean uniform strict contraction.

Complement forcing high projected at homogeneous X_q=q+y_q:
  −P_H[X_q² Z/6+X_q Z²/6+Z³/18]+aP_H[2DX_q DZ+|DZ|²].
Pair with v. For random Z with deterministic L4 cap (may depend arbitrarily on high noise), ||X_q² Z||₂≤||X_q||₈² ε, ||DX_q·DZ||₂≤C||DX_q||₄ ε, true homogeneous high local moments and smooth band derivative bound. Absorb linear metric energy. Cross X_q Z² pair≤||v||₄||X_q||₄ ε², Z³ pair≤||v||₄ ε³; Young against retained quartic yields residual O(ε^(8/3)+ε⁴)≤Cε². |DZ|² L²≤Cε². Thus pullback and finite-time energy
  E sup_window||w||₂²+E∫_window||w||₄⁴≤C_T ε²,
initial E||w||²≤Cε² from negative metric damping. Because w=(I−sK)v, smooth derivative band L4 bound transfers v quartic to w. Constant deterministic profile stationary comparison gives E||w||²+E||w||₄⁴≤Cε² and |bar B(q+Z)−bar B(q)|≤Cε.

For deterministic zero-mean Z, or random adaptive in fixed d_R-dimensional nonzero Fourier subspace with L4 cap, apply ROUND25 exact finite-time average scalar force adjoint formula. Total g=w+Z has probability×time×space Lr=O_T(ε^(2/r)), 2≤r≤4. Actual homogeneous adjoint ζ all fixed local moments proven; nonlinear terms via Hölder ≤C_T ε^(2−2/p), p>4; start Cε e^-κT. Linear kernel expected zero by translation; each fixed normalized basis coefficient Var≤C_T/V (ROUND25 independent proof), ||Z||₂≤ε ⇒ adaptive linear bound C_T ε sqrt(d_R/V) (no independence required). Thus
  **E|I|/ε≤C e^-κT+C_T sqrt(d_R/V)+C_T ε^(1−2/p)→0**
if d_R=oV, ε→0, fixed T then T→∞. For deterministic stationary zero-mean profile this is uniform o(||Z||4) reference mean force response. For adaptive histories it concerns terminal unit-time average, exactly as ROUND25. Does not pay actual thermal low field which may be extensive; actual critical small soft block can have L4>sqrtS, so rate needed before treating as o sqrtS.

## 1/3. Actual zero-centered critical candidate with vanishing residual low L4 needs extensive entropy mismatch

Same actual cube L,H and full actual ell=P_L X=q+Z with Z nonzero low field. True conditional μ_ell compared with actual clamped ν_ell. ROUND26 exact original T2/LSI mismatch budget (now β=.218 or .22 cube with new positive source):
  |Eρ b_q−Eμ_L barB_H(ell)|²≤C barD/V,
  barD=E D(μ_ell||ν_ell), Σ_lag≥(2/C_H) barD.
If genuine regular actual critical sequence m→0,S=Var q→0 and E||Z||₄⁴→0, cube L4 uniform and true Q aggregate moments ensure uniform integrability. By true clamped L4 comparison and mean q continuity, E barB_H(ell)≥c>0 from q=0 cube sign, uniformly τ in original mass range. Stationarity E b_q=0. Hence **barD≥c V, Σ_lag≥c' V**. This excludes zero-centered criticality + vanishing low local background + subextensive entropy tracking simultaneously. Stronger than Ωχ restoring branch: field-like source order1 needs extensive mismatch. Conversely any two narrow symmetric q branches m and −m with vanishing remaining low profile and subextensive D would need B(m)=B(−m)=0, contradicted by positive even cube source covering actual mean envelope. Not ruling out shifted critical point; actual other-low thermal background or extensive D may cancel source. Do not assume low volume fraction implies small L4 (criticality makes that dangerous).

G2/3: actual high cube reference exp high skeleton KL rate upper at fixed physical .004R² from ROUND37 despite extensive high active EPR and true positive even source. Original polynomial critical arrow if exists must arise via actual low-controlled mean/current/history, not isolated high reference. Formal analytic-background-subtracted EPR and actual original same-family camera ordering/clock/Jp still OPEN. Original Gate D not passed; zero new integration.