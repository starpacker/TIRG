# Actual routed UV masks: simultaneous cap geometry, connected lens, and precise weighted surface debt

Source-only geometry/audit for original sharp Fourier M1, critical pure-J² Hodge/SD/Schur residual. Companion fn_field_actual_sum_leg/ACTUAL_CRITICAL_HIGH_INDEX_HODGE_SCHUR_ANISOTROPY_ZH.md and ACTUAL_CRITICAL_TADPOLE_CONNECTED_SD_RESIDUAL_ZH.md. No physical samples, no Git, no inference of full Jp.

## 1. Fixed simultaneous shifts, exact union versus overlap

For high vector x in original B_R, require all x−s retained for finite fixed set S containing0. Leading loss radial thickness is max_{s∈S}(−s·ω)≥0 at ω=x/R. By root multishift sharp boundary theorem (or prior radial lattice loss) leading count R² ∫_{S²} max_s(−s·ω)dω for bounded fixed shifts. For planar S, convex hull C, integral=π/2 perimeter(C) (degenerate segment perimeter 2 length). Reason support homogeneous: integrate polar θ yields ∫sin²θ dθ=π/2, planar support integral equals perimeter. Translation of shift set changes only linear support, integrates zero. For pair {0,j,k},
  union =π/2 (|j|+|k|+|j−k|), overlap=π/2(|j|+|k|−|j−k|),
not zero in general. This is same identity for even weighted angular trace w(ω): define C_w(j)=∫(−j·ω)_+ w=½∫|j·ω|w. Pointwise max(0,a,b)−min(0,a,b)=(|a|+|b|+|a−b|)/2 gives
  C_union,w=(C_w(j)+C_w(k)+C_w(j−k))/2,
  C_overlap,w=(C_w(j)+C_w(k)−C_w(j−k))/2.
Valid for signed even weight under integrability (not requiring positive). If not even, additional odd contribution from max+min; single-shift C_w(j)=½∫|j·ω| w_e−½ j·∫ω w_o for actual x−j convention. Under + shift orientation sign of odd term reverses. Radial deterministic scalar weight constant leads ordinary |j|; actual connected moment not necessarily radial/even.

## 2. Audit of actual routed masks: no fictive additional cutoff

(A) Mixed Hodge cross from reference M_{ij}=m_{ij}X_{−i−j}, i∈H,j,k∈L, Q low-index:
  Σ m_ij E[X_{i+j} (φ²)_{k−i} Q_kj].
After x=i+j,q=k+j and antisym j↔k exact difference of TWO single-mask branches:
  [1_{x−j∈H} m_{x−j,j}−1_{x−k∈H} m_{x−k,k}] E[X_x(φ²)_{q−x}Q_kj].
Each branch outer shifts {0,j} or {0,k}; they are subtracted, not multiplied. Thus geometric leading scalar difference proportional |j|−|k| genuinely, **not** union of both. Quartic Hess φ² is ambient product, may carry up to2R momentum. Imposing extra retention of transfer k−i or q−x itself would incorrectly change original Hess. Only constituent Fourier roots retained.

(B) True cubic/connected sextic SD: (φ³)_x includes triples p+r+s=x, all retained; (φ²)_{q−x} additional t+v=q−x, each retained. No extra fixed x±q mask unless an actual projected field at that momentum. Fully radial cross-paired subclass s=q, t=−p,v=−r gives p+r=x−q. If both p,r high outer, p-domain H∩(x−q−H), intersection/lens of separation |x−q|=O(R); not fixed shift cap. Two high variables independent except sum; x still single branch mask above. Lens volume O(R³), actual radial powers E[S_p S_r X_q Q] weight NOT known uniform. At x outer, geometric lens with q fixed may admit radial limiting volume for uniform scalar weight, but actual weights and correlations not controlled. Thus no geometry-only cancellation of true connected term with scalar SD term. Remaining nonpairable sextic has variable shifts depending on p,r,s,t, not fixed low-only cap problem.

(C) True conditional HS covariance W_{p,x}=A1_H^-1 constant column x, T_q(p,x)=X_{q−x+p}, both p,x∈H. Third field imposes q−x+p retained; for fixed x, p∈H∩(x−q+B_R), again variable displacement. Comparing x→x+ℓ and p→p+ℓ leaves third field charge exactly unchanged; each of x,p sees ONE additional fixed shift if comparing common support. Products of two shifted kernels may enforce two distinct shifts on same variable; only THEN union/overlap formula appropriate. Direct trace with antisym coefficient d_x still as (A), no fictitious union.

(D) Two-form Schur LL ↔ LH ↔ HH: Hess multiplies on one index, original LL-HH block zero. High-high source with i+l=−q fixed low charge constrains i∈B_R, i+q∈B_R (one fixed q shift); sequential Hess transfer i→k low, l→j low through φ² factors does NOT constrain those factor transfer momenta themselves to B_R. Their internal roots give variable lens. Full Schur resolvents have field coefficient dependence and no reduction to a single fixed high lattice loop without additional algebra. In squared low→mixed residual norm, same high index retained; cross terms between different receiver shifts can have actual simultaneous masks if explicit shifted projectors appear. For compressed multiplication/shift commutator boundary operators B_j=P M_f (I−P) T_j P etc, cross overlap on same input columns indeed count overlap of lost-j and lost-k. It is not product of rank fractions: generally O(R²), not O(R) or negligible.

## 3. Fixed low rows: exact leading coefficients divided by π

Use original A a=(1,0), b=(1,1), c=(1,2), original B c_B=(2,1), e=c−b=(0,1), d=b+c=(2,3). All omitted z=0. The following are actual geometric constants if the indicated *simultaneous same-index* masks occur; direct mixed row remains difference of separate caps.
| shifts j,k | union/π | overlap/π |
|---|---|---|
| b,c | (√2+√5+1)/2 | (√2+√5−1)/2 |
| b,−c | (√2+√5+√13)/2 | (√2+√5−√13)/2 |
| −c_B,a | (√5+1+√10)/2 | (√5+1−√10)/2 |
| −c_B,b | (√5+√2+√13)/2 | (√5+√2−√13)/2 |
| e,d | (1+√13+√8)/2 | (1+√13−√8)/2 |
| b,b+c (cumulative) | (√2+√13+√5)/2 | (√2+√13−√5)/2 |

All exact geometric unweighted constants; code check.py verifies integer counts at R16,32,64 and inclusion-exclusion (no stochastic data). LEDGER.json records numeric displays, not replacing formulas.

A genuine single high loop with cumulative fixed shifts {0,j,j+k} has triangle perimeter |j|+|k|+|j+k|; cyclic rotations and reversal of its three edges translate/reflect same hull, leading unweighted surface identical. Thus if actual signed terms truly have identical scalar weights and just cyclic location, common perimeter could cancel. Not implied by current connected ledger, which has variable lens.

For original A neutral four-edge closure {a,c,−b,−b}, **different time orderings do not all give same geometric constant**. Adjacent order (a,c,−b,−b) gives cumulative shifts {0,a,2b,b}, hull triangle perimeter 1+√5+2√2. Interleaved (a,−b,c,−b) gives {0,a,a−b,b}, hull parallelogram perimeter 2+2√2. Loss difference π/2(√5−1)R². Cyclic/reversal within each class preserve; exchanging classes does not. If corresponding physical loops are present, kinetics/coefficients must justify any cancellation across classes; geometry alone cannot. This is conditional geometry, not a claim actual true nonGaussian sextic reduces to these loops.

## 4. What actual weighted surface would settle cancellation

For each low pair j,k and Q, define weight F_R(x;q,Q)=Eμ[X_x(φ²)_{q−x}Q_kj], or exact SD numerator after tadpole denominator. Mixed surface involves the *same* actual F for both masks, so needs boundary weighted loss functional
  B_R(s;F_R)=Σ_{x∈B_R, x−s∉B_R} F_R(x;q,Q).
For combined masks use union of lost sets and same weight, not independent marginals. A sufficient mathematical interface is directional boundary trace convergence of R² F_R / independent physical normalization, uniform across fixed-thickness outer strips (or direct convergence of these B_R functionals). Then limit is weighted cap integral. Ordinary bulk Lp or shell energy alone does not imply this microscopic boundary trace. In true SD split scalar weight is deterministic radial multiple E[X_qQ]/(K_x+r_eff), exact as previous report. Connected/score derivative weights may be anisotropic and evenness at fixed q not guaranteed: conjugation maps (x,q,Q)→(−x,−q,bar Q), not x→−x holding q. For linear Q and positive radial subclass some terms known positive, others genuinely non-pairable. They need their actual joint angular boundary amplitudes and sign correlations. Only actual matched weighted coefficients can cancel scalar |k| exterior surface, not incidence geometry alone.

No new physical measurement, no finite-drive extrapolation or critical Jp/Gate D conclusion.
