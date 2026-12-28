# AMA 两本征源的真实有限盒可辨识性：SL/SH 真实响应、Gaussian rank 与非退化物理源证书

2026-12-28。原实际连续 R3 r=u=1,H=0,g=.02, 123实 Fourier modes，原 A/B 观测与 h=.004 不改。数学-only，零新增物理积分，不打开确认。采用 root AMA_ONE_LOOP_EIGENFIELD_AND_STATIC_TRIAD_AUDIT_ZH.md 的 primary convention (Caballero–Cates PRL124 240604, arXiv2002.02281 eq11): independent eigenfields λ,J=λ+κ1。工程 K=9|k|²、V=1。不能把 λ 或 J 的裸有限盒坐标直接标为临界 p_R、J_R。

## 1. 真实源，而非事后静态拟合

物理 quadratic vertex
 b_i^q=Σ_{p+q=i}[λ p·q−(J−λ)(K_p+K_q)] X_p X_q
      =Σ[λ(K_i+K_p+K_q)/2−J(K_p+K_q)] X_p X_q.
实际保留 sharp P（以下空间导数用原工程 scale）。因此精确独立 drift directions
 Vλ=∇Fλ=−P|∇φ|²−2P(φΔφ), Fλ=∫φ|∇φ|²,
 VJ=2P(φΔφ).
真实 frozen λ=J=−g, hence λVλ+JVJ= gP|∇φ|². λ direction 真梯度，J direction 不是自动的 true stationary solenoidal field。实际 μ smooth positive, L† 为相对真正 μ 的伴随。独立物理 response score χ_α, α=λ,J:
 L†χ_α=div_μ Vα, μχ=0.
对 T_L=Re(X_a X_e bar X_b), T_H=Re(X_a X_b bar X_d)，真正 ordinary response matrix
 R_{iα}=∂_α μ T_i = μ[T_i χ_α]
        = μ[Vα·∇ψ_i],   −Lψ_i=T_i−μ T_i.
若保持实际独立 field/mass calibration observables C，physical controls η=(H,r)，则需要真实 Schur
 R^cal_{T,λJ}=R_{T,λJ}−R_{Tη}(R_{Cη})^-1 R_{C,λJ}.
原强收缩报告已证 field/mass ordinary susceptibility 非退化 (ORIGINAL_R3_ORDINARY_RESPONSE_GRAM_ZH.md)，但不等于这条 cubic Schur 分子。λ/J 的微扰存在性 R3 可由真实 C38 strict contraction margin 和 finite-dimensional polynomial bound 局部保证：Vλ,VJ 的 symmetric derivative 在固定有限 R 至多 C||X||||w||²；真负 quartic Hessian余量 −c∫φ²w², compact unit-sphere product gives ≥c_R||X||²||w||², Young absorb sufficiently small parameter perturbation retaining r/2. Actual stationary polynomial moments and tangent/score domains justify local response; no uniform R scale claimed.

旧 strict finite-g static SL,SH 从已核验 collaborator 主 price: SL∈[−.00019697098118192178,−.00017964933366821453], SH∈[−.00005401422562452118,−.00005155102110242128]. Since passive g=0 even => SL=SH=0, these pay only integrated response along bare λ=J=−g path: mean ∂g SL ∈[−.0098485491,−.0089824667], SH∈[−.0027007113,−.0025775510] over 0→.02 (assuming actual smooth family; existing R3 contraction extends over smaller g). Neither endpoint partial nor independently calibrated λ/J matrix. Cannot fit static values to Gaussian columns and call it physical p_R.

## 2. Gaussian fixture: exact rank but moderate conditioning

In mathematical u=0 source reference, Λ_i=K_i+m>0,S_i=D/Λ_i. For three distinct nonzero neutral legs, stationary first-order Ward gives
 C3^(1)=(S_i S_j S_k/D)[λ KΣ−2J(KΣ−Σ K_iΛ_i/ΛΣ)].
This Gaussian reference only (cutoff stabilization for infinitesimal source can be used), not actual μ. Define k=K_a=9; L triangle K=(k,k,2k), H=(k,2k,5k). Normalize each row by geometric factor Sprod/D:
 row_L=[4k,−4k(5k+4m)/(4k+3m)],
 row_H=[8k,−4k(17k+8m)/(8k+3m)].
Exact det=16 k³(12k+11m)/[(4k+3m)(8k+3m)]>0 if m>−k. As m→∞ rows approach collinearity, relative conditioning not automatically uniform. At m=1,D=1:
 normalized rows [36,−588/13], [72,−1932/25], determinant154224/325,
 raw rows [9/475,−147/6175], [18/2185,−21/2375], determinant9639/337309375.
General 2×2 rigorous κ₂≤||M||_F²/|det M|; normalized m=1 ≤30.552034 (SVD nominal30.5193), raw nominal37.4787, normalized by Gaussian triad RMS nominal26.0271. Actual reference m=2.974 yields normalized det45591336000/100977169, cond≤32.657253. All exact rational numbers in AMA_SOURCE_BUDGET.json. Calibration H/r derivatives of Gaussian nonzero neutral triads vanish at source zero (mean zero, uniform H affects only zero mode), but actual interacting calibration cross terms not inferred.

## 3. Actual instantaneous SL/SH source matrix: disconnected part protected, connected not yet

For actual stationary generator on T_i, products of three nonopposite legs have zero diffusion trace; exact Ward
 0=−(KΣ+3r) μT_i−(u/6)Σ_leg μ Re[(Pφ³)_leg ∏other X]+λ A_{iλ}+J A_{iJ},
 A_{iα}=μ[Vα·∇T_i].
A actual instantaneous source not equal R ordinary derivative (needs Poisson above). By translation nonzero mode means zero, exact four-point cumulant decomposition permits disconnected pairings only when inserted p,q are opposite to the other two legs (nonzero distinct). Thus with true P_a=P_e,P_b,P_c=P_d:
 A_Lλ^disc=36(P_a²+2P_aP_b),
 A_LJ^disc=−36P_a²−108P_aP_b,
 A_Hλ^disc=72(P_aP_b+P_aP_c+P_bP_c),
 A_HJ^disc=−54P_aP_b−108P_aP_c−126P_bP_c.
Remaining connected quartic sums include all actual hidden p+q fixed (not Gaussian Wick-zero). With inherited original collaborator confirmed outward powers P_a∈[.083712,.083830],P_b∈[.047734,.047763],P_c∈[.020851,.020855] (rg/curvature.md from TIRG_Phase03_mixing, root verified archive in COLLABORATOR_MIXING_AND_D3_COMBINED_ZH.md), exact rational A_disc:
 [[.53998258176,.54127488528], [-.68541788772,-.683835291648]] L,
 [[.485041619088,.48588078996],[-.53053643385,-.529698793212]] H.
Conservative det_disc∈[.04452252968144155,.04700326282433606], Frobenius≤1.132, σ_min≥.0393. Therefore connected source matrix spectral norm <.0393 would suffice instantaneous source rank. **Not proved:** existing protected SL/SH, pentad and degree-six closure prices do not cover this new all-hidden connected weighted quartic source or Poisson time response. No old large graph replay after cloud reset; these arithmetic bounds conditional on verified inherited powers. This specifies meaningful target for any later source control, not a Gaussian substitution.

## 4. NEW actual auxiliary physical source/ordinary response strictly full rank

Even though SL/SH rank unpaid, actual λ,J sources are not intrinsically degenerate in full physics. Key identity
 VJ+2 Vλ=−P Δ(φ²)=K Pφ².
Use two independently defined mathematical physical probes U₁=X0 (uniform mode), U₂=Fc=(1/3)∫φ³, ∇Fc=Pφ². Define G=Eμ∫|∇φ|², U=Eμ||∇Pφ²||². Actual source A_aux=μ[Vα·∇U_i]:
 A_{1λ}=G, A_{1J}=−2G (exact periodic IBP),
 A_{2J}+2 A_{2λ}=U.
Hence det A_aux=G U>0 on true full-support density; nonzero polynomial gradients. If λ/J score sources were proportional in div_μ sense, these two physical test functions would give contradiction. This is independent of hidden Gaussian correlations or actual v.

More strongly, take **frozen mathematical observables O_i=−L_baseline U_i**, not recomputing L after parameter shift. Exact actual ordinary local response ∂_α μ_η O_i|0 =−μ[U_i L†χ_α]=μ[Vα·∇U_i]=A_aux. Thus this is genuine strict independent static response rank of two physical generator probes, not merely a vector field norm. They are legitimate mathematical source probes, NOT claimed available original camera readouts or performed new perturbation experiments; may be used in independent physics matching design. Full actual λ/J local identifiable before calibration. Uniform field/mass compensation may remove some directions: X0 source probe overlaps existing uniform field control. Specific VJ+2Vλ cannot be made div_μ-zero by adding c_H e0 alone (test X0 forces c_H=0, Fc gives U>0). Both controls or SL/SH response rank remain separate.

Quantitative ORIGINAL true R3 lower: Let Y_a=(Pφ²)_a, ∂X0 Y_a=2 X_a, S=|X_a|². Bounded ψ=bar X_a/(1+S) has |ψ|≤1/2 and ∂0ψ=0. Real zero-mode integration by parts at true μ:
 2 E[S/(1+S)]=−E[ψ Y_a w0], w0=∂0 logρ.
Hence E|Y_a|²≥16(E S/(1+S))²/I_total (true total Fisher). By Cauchy E S/(1+S)≥P_a²/(P_a+E S²)≥P_a/(3+P_a), since actual original strong contraction r=1 yields Poincare Var S≤EΓ(S)/r=2P_a. Fisher identity I_total=TrK+rN+(uN/2)EZ (active trace zero); original N123,TrK6372, restored ORIGINAL_R3_ORDINARY_RESPONSE_GRAM_ZH.md cert EZ≤4.37358222603 gives I≤6763.975306900845. Old bound P_a≥.083712 then
 E|Y_a|²≥1.74319424532525e−6,
 U≥2K_a E|Y_a|²≥3.13774964158545e−5,
 G≥2(9Pa+18Pb+45Pc)≥5.10183.
Thus **det actual auxiliary ordinary matrix≥18620879533056000000/116320408474520249832283 >.0001600826525392**.
All display outward loosened; exact fractions and interval proof in AMA_SOURCE_BUDGET.json SHA256 48e946c63992a0f03be24b9afaebf408867019a16d1e18d2e813eff6a41226f8, source script included. Uses same original parameter/old moment cert conditions; no new physical integrations or stationary inverse numerical estimate.

## 5. Scientific status

Gaussian fixture strictly distinguishes λ/J via original two triangle geometries but not actual interacting response. Actual physical auxiliary source and fixed-generator ordinary response rank strictly quantitative, plus disconnected camera-source rank and explicit connected fee target .0393. Still missing full actual SL/SH source/ordinary Schur rank and critical eigenoperator matching (especially J-generated parity imbalance/competing A J² channel). Actual ordinary response does not itself establish Wilson p_R, scale norm or movie flux. Original Gate D remains not passed; no new physical runs or claims of measured parameter probes.
