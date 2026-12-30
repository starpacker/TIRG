# 夜间并行轮 40：将真实 clamped 生成场扩展到 98.96% 谱体积，complete-metric trust-region 与双 cubic 偏差证书

**Gate D OPEN。** 原 fixed-drive M1、τ≥−.234、zero field、sharp cutoff 不变；仅原实际 clamped deterministic-complement high reference 的严格解析与整数有理数网格核验，**0 新物理积分**。本轮真正提升此前 ROUND23 的 field-like source lower：不以普通 Euclidean 估计重复堆盒，使用原已证 full high common metric 的 weighted forcing trust-region，另保留高方差 cubic term 的独立 negative-Sobolev bound。得到更大 high union（β=.218, 98.964% modes）q=0 严格正场偏向；在 β=.26、.28 等原同一 band 认证明显更大的 q interval。仍不能将 prescribed complement 当成原 actual endogenous stationary law。

## 1. Exact original common-metric stationary secant：保留谱而非只取最坏 κ

原 high H={β≤|p/R|≤1}, any bounded homogeneous complement q。真实 passive interacting Gibbs Y、真实 active clamped y, same original high Brownian。w=y−Y, z=q+(y+Y)/2, K_w=||D w||_{L²(Ω,x)}, Q_w^4=E∫w⁴, Z_w²=E∫z²w²。No Gaussian active or passive approximation.

重新使用 [826822c](https://github.com/starpacker/TIRG/commit/826822c) 的 actual common metric，令 s=1/4，G=I−sK，M=G^−1（s=1/4 时 retained quartic coefficient 0，但线性 restoring strictly positive for tested β≥.20）。原 actual high Jacobian A=−9K−τ−P_H X²P_H/6+2aP_H D X·D. 该 proof 对 s≤1/4 成立：
  <G v,A* v> ≤ −<G v,F(K)v> − (1−4s)||Xv||²/6,
  F(k)=9k−.234−(6a²/s) k(1−s k)
      =6.6672 k+.5832 k²−.234 (k=physical radius squared).
同一 metric 对 forward A congruence gives <M u,A u>≤−<M u,F(K)u>; 任意 actual complete background，精确 nonlinear secant averaging 保持。因此 coupled stationary y,Y:
  **E <w,M F(K) w> ≤ a E <w,M P_H |D Y|²>.**             (1)
没有用 Gaussian closure；noise cancels, τ≥−.234 可用最深 mass worst bound。

q_min = min_{k∈[β²,1]} M(k)F(k)/k at k=β² (numerator F/k increasing positive; denominator G decreasing positive). 普通 weighted Cauchy:
  K_w² ≤ a²/q_min E ∑_{l∈H} M(k_l)/F(k_l) |β_Y,l|².
这一项比旧 Euclidean secant 只靠 quartic feedback 的 K cap 显著小。进一步不丢 spectral geometry。For any 0<λ<q_min,
  λ K_w² ≤ E<a Mβ_Y,w>−E<w,(M F−λ K)w>
          ≤ (a²/4) E< Mβ_Y,(M F−λ K)^−1 Mβ_Y>.
Thus **trust-region sharper**
  K_w² ≤ a²/(4λ) E∑ M(k_l)²/(M F−λ k_l)|β_Y,l|².        (2)
选择 fixed candidates λ=.65 q_min 和 .80 q_min；每种均 independent rigorous bound，取最小。并保留 previous qcap/kcap from ordinary secant，所有限制为同一实际 y−Y law。

## 2. Exact BL forcing integral with output weight and cubic bound

真 passive high conditional covariance upper via Brascamp–Lieb Hessian≥V(9K−.234). Original ROUND23 nonzero high coefficient:
  E |β_Y,k|² ≤ (4/V²) ∑_{p+q=k,p,q∈H} (p·q)²/(λ_p λ_q), λ_p=9p²−.234.
Thus base negative-Sobolev continuum upper integral for F_K²/a² as archived:
  8π²∫_β¹∫_β¹ [r s/(λ_r λ_s)]
        ∫_{max(β,|r−s|)}^{min(1,r+s)}
             (w²−r²−s²)² dw/w drds.
For (1) multiply inner integral weight r_0(k)=k M(k)/F(k), k=w². For (2) multiply r_λ(k)=k M(k)²/(M F−λ k). Inverses
  r_0^-1=G(k)F(k)/k,  r_λ^-1=G(k)F(k)/k−λ G(k)².
These are strictly concave on [β²,1] (second derivative −2(.25)(.5832)−2(.234)/k³ [and −2λ(.25)²]), positive under λ<q_min. Therefore **max weight on any subinterval is at endpoint**, no sampling assumption. Integer grid N=500 radial cells, output inner bins length≤20 integer cells. Integrate unweighted polynomial primitive exactly per output bin (same atanh rational log bound as ROUND23), multiply by outward max endpoint of actual r_λ. Conservative continuum-to-eventual-lattice padding .00002 on each new integral, since for fixed β and λ the denominators positive and boundary Riemann measure zero. Base old integral/variance padding .00001 retained. All arithmetic BigInt, no floating integration or random samples.

Second independent cubic upper. Let X0=q+Y and active X1=X0+w, midpoint z. For actual scalar mean force:
  \bar B_a−\bar B_0 = a E||D X1||²−E∫(X1³−X0³)/18.
Use two exact cubic representations. Old (3 z² w+w³/4) yields
  C_old=3 Z_w(sqrt(q²+σ0²)+K_w/(2β)) + Q_w² K_w/(4β).
New (3 X0²w+3 z w²−w³/2) yields
  C_new=3 K_w F_X2 + 3 Z_w K_w/β + Q_w² K_w/(2β),
  F_X2²=E||K_H^-1/2 P_H X0²||².
Real passive mean zero for nonzero k (homogeneous q), exact BL derivative for X0²_k gives
  F_X2² ≤ 16π q² ∫_β^1 dr/(9r²−.234)
          +32π² ∫_β^1∫_β^1 r s/(λ_r λ_s)
                    ∫_{w0}^{w1} dw/w drds .
For mean q term uses mode p=k and X0 constant; other term uses true Y mode covariance via BL; no Wick equality. Same integer grid with analytic log and outward pad .00002. Both upper bounds are valid simultaneously: take min(C_old,C_new).

Finally old Euclidean secant retains exact positive quartic and midpoint Z:
  (9−.234/β²) K_w² +Q_w^4/72+Z_w²/6
       ≤ [ F_K+2a d_G Q_w+a Q_w²/2] K_w.
This determines feasible (K_w,Q_w) boxes and Z upper. Combine with new Kcap from (1),(2), and passive true initial G lower:
  E||DX1||² ≥ (sqrt(G_Y^lower)−K_w)_+².
All constants same original a=.18 sqrt3, original passive dominance, no new data. Certify strict (18 a G_{lower}−min(C_old,C_new)>0) uniformly boxes using integer grid ΔK=ΔQ=.001 with old global cap and tighter metric Kcap. Source code and every positive/negative test retained.

## 1. Certified improved clamped field scope (conservative source units)

Replay with `node certify_weighted_metric.js`; `RESULTS.jsonl` contains every final trust-region test. See companion exact JSONL rows. Among positive strict eventual R tests:
- β=.218, q=0, source lower >.00673 (high fraction 1−.218³=98.9639768%).
- β=.22, |q|≤.4, source >.00564 (98.9352%).
- β=.224, |q|≤.7, source >.00437.
- β=.23, |q|≤.9, source >.00728 (|q|≤.5 gives >.02553).
- β=.24, |q|≤1.3, source >.00516.
- β=.25, |q|≤1.5, source >.00971.
- β=.26, |q|≤1.7, source >.01218 (ROUND23 same β only |q|≤.3 was certified).
- β=.28, |q|≤2.1, source >.01098.
- β=.30, |q|≤2.5, source >.01070 (ROUND23 β=.30 only |q|≤1.1).
- β=.35, |q|≤2.6, source >.03316.
β=.214,.216 at q=0 not certified; negative margins retained (inconclusive, not actual opposite sign). Extra attempts are archived in results. All bounds are eventual finite R for fixed β and homogeneous q, not fitted scale behavior. The new improved testing set was mathematical bound exploration (not sample acquisition), so no data-driven threshold issue. Original passive force odd in q by reflection; thus
 **\bar B_a(q)+\bar B_a(−q) ≥2 c_β,qmax>0**
 for any |q|≤certified interval. It is now difficult for nearly-whole homogeneous clamped high reference to be neutral anywhere in original mean range; actual remaining low complement below β and its stochastic conditional history feedback still must be included. No claim original full zero-field critical family excluded/stabilized. This strengthens ROUND39 deterministic field bias with genuine finite-noise interacting *conditional reference* field bias, but not full original renormalized neutral line.

## 2/3. Broadened true high reference remains fast and has positive extensive irreversible current

Common metric F(k)>0 for β=.218 (k=.047524 gives κ>0.083); at .22 κ>0.090, uniform high metric still .75 I≤G≤I. Therefore original actual clamped high reference for the 98.96% retained union has true Gaussian-input Poincare/L² mixing with positive constant, independent R. ROUND37 full high-state sparse Markov skeleton KL rate bound applies:
  κ_sparse,H ≤ C V exp(−2 κ_H(t_frame−1))/t_frame,
  t_frame=.004 R² original physical cadence.
No need finite detector dimension or Gaussian state assumption. Since band huge but strictly stable when complement prescribed, its intrinsic conditional-reference trajectory cannot carry polynomial sparse arrow. This is counterpart of broadened positive even generated field.

Actual high active reference EPR extensive lower remains available in new β=.22 and q range ≤.4. Table G_Y lower>.433, K_w≤.079, hence G_y≥(sqrt(.433)−.079)^2>.335. y L4 bound by actual passive domination and Q_w<1.947 cap, so Q_y≤C fixed. True high score trace from stationary div and bounded variance gives O(V²) (e.g. use original band n<4.189, n2<2.514), active curl exact (Db−Db^*=-2a T_y). For high retained band with β≤.35, ROUND23 uniform λ_H(k)>.00008 V|k|² geometry (choose p+k/2 near .2 khat+.55 v_perp) still valid. Thus E||T_y||HS²≥c V G_y≥c V. Pointwise clip y at fixed large M (Q_y bound) yields strict curl work lower as in ROUND15/23; Cauchy true score+div denominator O(V) gives actual EPR Σ_H≥c V, upper O(V) by original active drift projection and high moments. Therefore almost the whole band **in the prescribed reference** has nonzero extensive irreversibility while long-record sparse KL exponentially tiny. This is not actual full EPR singular subtraction; original endogenous other-low feedback may imprint slow correlations on high state, exactly ROUND33/35 reconstruction/low frequency branch. No actual A/B critical ordering or Jp dominance inferred.

**Verdict**：Original first gate actual population and low-history response unproved. New rigorous near-full clamped positive even field and full high fast reference substantially tighten previous proof, while preserving explicit remaining low complement. Original second/third gates remain OPEN. Zero physical integrations, original detector and confirmation unchanged.