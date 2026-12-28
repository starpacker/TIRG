# 实际 A 的中性电影部门：真实非零有向曲率、共同边缘与不可付的无符号传播界

2026-12-28。原真实连续 Galerkin fixed physical drive，不新增物理采样、不改相机/间隔、确认集不打开。引用协作者 TIRG_Phase03_mixing/rg/curvature.md 中已推导的 power/resonant curl table（以下不把该代数当新发现）；结合已严格认证 source prices 给 neutral-only 数值和观察部门的精确区分。A 的 m=0 不可直接删除。

## 1. 真实际中性功率曲率及严格原 R3 符号

记 S_i=|X_i|², P_i=E S_i。原两边缘 power witness
 F_ij(t)=μ[S_i P_t S_j−S_j P_t S_i].
这里 P_t 为真实正向完整半群。原 +drive stationary μ。真实 generator L=Δ+b·∇、Db row-output (Db)_{ij}=∂_j b_i。Stationarity L(f Lg) gives
 F''(0+)=2μ[∇S_j·∇LS_i−∇S_i·∇LS_j].
i≠±j，gradient/Hessian 支撑在相异 Fourier pair，故 Hessian drift/gradient diffusion cross terms 0，
 F''(0+)=2 μ[∇S_j·(Dbᵀ−Db)∇S_i].
被动 Hessian 对称，精确消除。复 Fourier route 或实空间 δφ=φ_i 对 ∇S_i route 皆得
 F''=4g μ∫ ∇φ·(φ_i∇φ_j−φ_j∇φ_i)
     =4g(K_j−K_i) μ∫φ φ_i φ_j
     =8g(K_j−K_i) Re μ[X_i X_(j−i)bar X_j + X_i X_j bar X_(i+j)].
缺失 cutoff mode 按0。注意如果定义相反 F=μ[S_j P S_i−S_i P S_j]，整体变号；此处明确原 F。使用工程单位 V=1,K_i=9|i|²,g=.02 for R3，协作者一般物理公式对应 g/√V。全阶真实 fixed-drive identity（非 weak drive Taylor in g），正时距右曲率，不将 h→0 与 ξ 极限交换。

取 a=(1,0), b=(1,1)（相机 b 负号即 conjugate，不影响 powers），c=(1,2),d=(2,1),e=(0,1)。a,b 两模历史实际 A/B 共有。协作者已经核验的真实 strict original R3 主 source prices: tirg_collaborator_mixing/TIRG_Phase03_mixing/main/price.json SHA256 972d5bbf050baf0d7dff9398b3683c4c0b2ed62a0b8c5886a9ce67a4c373ee4a, root independently --wick PASS (source certificate conditions unchanged).
 SL=Re μ X_a X_e bar X_b ∈[-.00019697098118192178,-.00017964933366821453],
 SH=Re μ X_a X_b bar X_d ∈[-.00005401422562452118,-.00005155102110242128].
By exact rational arithmetic with 8g(K_b−K_a)=1.44:
 **F_ab''(0+)∈[-.0003614186978012778624,−.0003329285108697155664]**.
Hence actual raw phase-neutral observation NOT identically time reversible at all sufficiently short gaps (even if F'(0) unknown, nonzero curvature ensures F not identically zero, and a nonzero leading derivative determines small positive gap sign). Under field sign×translation both S_i unchanged; SL,SH reverse sign under drive flip, g also reverses. Thus signal is drive-even, exact allowed d×J mechanism, comes from neutral pair and hidden triangles not visible quartic winding.

Second common pair b,c (x↔y maps precisely to b,d B; same detector shell): original R3 b+c=(2,3) outside ball, c−b=e; cubic symmetry gives diff triangle SH. So **F_bc''(0+)∈[−.0002333414546979314976,−.0002227004111624599296]**, exact factor4.32. At larger R the second sum triangle may enter and must separately control; do not extrapolate. No fixed .004 positivity claimed.

Neutral normalized curvature versus B odd high-leg curvature: in original orientation up to sign B magnitude |F_B''|=4g K_a(4P_b+3P_a), hence |f_ab''/f_B''| = 2 |SL+SH| sqrt(P_c)/(sqrt(P_a P_b)(4P_b+3P_a)) with f_ab=F_ab/(P_aP_b), f_B=F_B/sqrt(P_aP_bP_c). If both signed physical normalized triads sL,sH matched to the independently physical p scale, low shell powers comparable up to next-power, noncancellation and time transport paid, then neutral curvature has same p extra factor. This is actual independent additional static matching direction, not a proof of general neutral sector. At fixed physical drive more neutral time patterns and hidden triads allowed; translation cannot collapse them to SL,SH.

## 2. Same-budget finite lag route and rigorous obstacle to absolute Cauchy pricing

Use original five frames at h=.004, disjoint time and mode detector products |Y_i|²−ν_i (unbiased by independent circular noise). For each lag j=1,2 average the power difference over all permitted edges; reversal odd, mean F_ij(jh), same original readout. Then
 F(2h)−2F(h)=∫_0^h∫_0^h F''(u+v)dudv,
 exactly eliminates F'(0). If M3=sup_(0≤t≤2h)|F'''(t)| finite, the deviation from h² F''(0) ≤h³ M3. For ab exact sufficient threshold
 M3 < .0003329285108697155664/.004 = .0832321277174288916.
Ordinary independent Taylor abs remainder gives weaker threshold (3/5)*...=.04993927663045733496. Signed integral bound weaker still.

Existing mathematical polynomial absolute-norm route CANNOT pay, even if all norms exact: by stationarity and contraction of true P_t in L²(μ),
 |F'''(t)|≤M_abs=||L†S_a||₂||L²S_b||₂+||L†S_b||₂||L²S_a||₂.
Known original true R3 global synchronous contraction r=1 follows same C38 weighted Bernstein with u=1,g=.02 (see fn_history_original_typical/ORIGINAL_R3_ORDINARY_RESPONSE_GRAM_ZH.md and weighted_bernstein_contraction/ACTUAL_R3_STRONG_CONTRACTION_AND_FIELD_CALIBRATION_ZH.md; use original r=1, not calibrated r=1.452). Actual gradient contraction and stationary energy integration imply Poincare with gap at least r=1 (Var f=2∫ EΓ(P_t f)dt≤ EΓ(f)/r). For powers Γ(S_i,S_i)=2 S_i. Write σ_i²=Var S_i≤2P_i/r. Then actual generator dissipative pairing yields
 ||L†S_i||₂,||LS_i||₂ ≥ 2P_i/σ_i ≥√(2rP_i),
 ||L²S_i||₂ ≥ r||LS_i||₂≥ r√(2rP_i)
(last from −〈LS_i,L²S_i〉=Dirichlet(LS_i)≥r||LS_i||² and LS_i centered).
Thus the particular chosen ABSOLUTE PRODUCT UPPER PROXY has a **strict lower bound**
 M_abs≥4r²√(P_a P_b)≥4√(.083712*.047734)> .2528527985,
 using original collaborator rg/curvature.md under same main source certificate for Pa,Pb. This already exceeds .0832321 by >3×, .0499393 by >5×. It is NOT a lower bound on actual F''' or actual remainder; signed cancellations can make F''' much smaller. Therefore spending huge degree-8 absolute norm graph effort cannot close this product proxy. Existing D_i, D_i^- L4 linear residual prices do not bound signed neutral-power F''' with cancellation. Need original fixed-time true antisymmetric propagation signed source, e.g. combine power/resonant as collaborator (their fifth-order kernel also unpaid), or another direct witness. No h=.004 result.

## 3. Raw independent phase quotient vs neutral Fourier sector of f

Let Q_i be independent per-mode GLOBAL phase quotient of its full five-frame complex history (not per-time phase; relative phases preserved), chosen center frame phase and rotate all frames; center nonzero a.s. by independent Gaussian detector. Group extra independent phase has three U(1) vs physical two translations; neutral average T0 uniform per-mode phases. Raw twirl posterior H_Q=∫(T0 D)^2/(T0 m)=E_m E[u|Q]^2, with u=D/m. Exact conditional variance H=H_Q+E_m Var(u|Q). Thus neutral *raw observation* physically meaningful, contains the power witness. f=D/sqrt m 的 Fourier m=0 contribution ∥T0 f∥² not necessarily H_Q. Derive exact orbit relation: w=m/(T0m), c=T0√w ∈(0,1]. f0=T0 f, f⊥=f−f0, f_Q=T0 D/sqrt(T0m). Then
 f_Q=c f0+T0[(√w−c)f⊥],
 |f_Q−c f0|²≤(1−c²)T0|f⊥|².
No m denominator approximation. Orbit anisotropy can mix winding info into raw neutral witness; only c=1 exact independent phase symmetry, or sufficient relative bounds on anisotropy and other sector energy, transfer lower/upper directly to f0. Actual physical quartic/active can produce resonant orbit density, no such general symmetry. Hence nonzero *raw* neutral curvature does not directly prove nonzero Fourier f0. New exact mixing condition, not conflation of sector definitions.

## 4. Common pair actual laws and conditional remainder

For actual +drive and reversed sign label s (direction), common (Q_a,Q_b) laws are identical in A/B. Actual cubic x↔y maps (b,c) to (b,d), same Gaussian noises by shells, so (Q_b,Q_c) and (Q_b,Q_d) laws also identical, including actual full time direction and source signs. (a,c)/(a,d) angles differ. Let u_abc=E[s|Q_a,Q_b,Q_c], u_ab=E[s|Q_a,Q_b]. Then
 H_Q,A=H_Q,ab+E|u_abc−u_ab|²,
 H_Q,B=H_Q,ab+E|u_abd−u_ab|².
Analogously KL chain rule with common ab base and conditional c/d. Cannot add two shared pair marginals as independent. To make dependence explicit set x=u_ab−u_b,y=u_bc−u_b,z=u_abc−u_b−x−y. Hilbert conditional projection gives
 H_Q,A−H_Q,b=||x||²+||y||²−2〈x,y〉+||z||²;
B has same x,y norm but possibly different cross correlation and residual. Thus even pairwise equality does not bound conditional third-mode direction. Common pair neutral arrows may have same pJ scale, but if their scale stronger, that alone breaks desired relative A suppression; exact ±g and translation do not exclude this.

Actual raw parity telescope previously proven gives full A Δ as d×B direct projected source plus d×reachable q (q forced by true B). Twirling over group phases preserves that identity for all product tests integrated over common phases. Thus both neutral and resonant RAW tests are true drive-even mixed source. To deduce same critical pJ upper, require independently uniform p_R overlap of d against *neutral reachable* charge-zero products, including hidden triads j±i and conditional neutral three-mode coupling, and projected ordinary dynamics B source J_R bound with signed time transport. Not enough that one visible A closure and one B triad show Jp. For f Fourier neutral additional orbit denominator mixing as §3. These are genuine actual operator conditions, not simply angular selection or a generic synthetic counterexample. No uniform source bounds or K_*²/(1+B*)=ξ^{o(1)} proved. Gate D not passed; zero new physical integrations.
