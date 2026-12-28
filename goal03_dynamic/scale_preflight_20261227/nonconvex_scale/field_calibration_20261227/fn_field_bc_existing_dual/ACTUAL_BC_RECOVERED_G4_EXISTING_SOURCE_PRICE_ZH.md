# 原 R3 M_bc：恢复四阶密度中心和已有定向源的严格组合价（零新大图）

同一 original actual continuous stationary M1, R3 r=u=1,H=0,g=.02，b,c 共用原功率读出、h=.004。不运行大型 rank7/8 stream/矩阵或新物理积分，不打开确认。恢复 archive SHA 由 root 核验，本次仅读取既有数学证明并精确组合 sources。与 prior fn_field_bc_static_preflight 和 root bc_actual_small_source 的原 actual stationary Q_bc 源相同。

## 1. Existing root source and g4 exact reconstruction

Root 已付 cube average + 13 low stationary controls SELECTED_STATIONARY_CONTROLS.json。用独立 direct Wick source和 actual Lword 重建**完全相同的 Q**（固定已存 coefficients，不重新选 controls）。Orbit canonical 6502 words，其 γ norm² 与 archived variance 逐 Fraction 相等，norm≈.00039534418227757704。零 γ mean。旧 sigma price |M_bc|≤.0001680971 即此 Q。

恢复四阶中心 recovery_archives/phase_shared/fn_history_original_typical/TIRG_Phase03_typical/upper/raw/g.json；按既有协作者 pentad_controls12.py 中 exact Decimal→10^12 grid 约定，848 canonical coefficients, exact g4−1 norm²≤(.189791559169243914)² independently checked. Density residual actual ||ρ−g4||₂≤.345526233362120686 来自恢复 collaborator base/357.json，同 main/wick.md、joint/proof.md 的原真 density certificate，不是新估计。已有 signed source rows 的 g4 centers 完全复算一致，验证第三列系数 convention:
 orbit-sum polynomial P=Σ p_I U_I, U_I average of Wick word orbit; γ norm weight m_I/(o_I∏q_i), g4 source expectation Σ p_I G_I/∏q_i.

对上述 exact Q，真实已有四阶中心
 Eγ[g4 Q]=+1.4154125781348768e−6,
 residual fee ε||Q||₂≤.00013660178618399887.
故真正原 actual static M_bc 直接区间
 **[−.00013518637360601012,+.00013801719876227987]**
 比先前 .0001680971 absolute price 缩紧约18%；未触碰新的高阶源图。

## 2. Combine already-paid actual source intervals, no inverse solve

构造同 original Wick basis 的已付物理 source polynomials: Pa,Pb,Pc,SL,SH,M,G,ell,ellb（definitions main/wick.md and decompose.md）。实际区间读取 collaborator main/price.json。M, G, triads 明确使用相同物理模式 geometry。ell,ellb 用 actual drift (D−q X) 而非 reference dynamics。
恢复 OBSERVED_PHASE_SOURCE_ROWS.json.gz 的 Ja,J_minus_b,Jc：逐 row verify canonical weight, full 3×3 Gram **exactly** equal stored rational; g4 centers **exactly** equal stored rational。使用原独立实际 7/8 stream 已付 SHARED_PRICE.json 真区间 (micro 转物理单位)，不重放 stream。三源 stationary combination Ja+2J_minus_b+Jc 是 exact zero polynomial in source rows，自动删除零 norm 方向，未假设独立。所有这些 source intervals 同一 actual ρ，不能增加独立概率假设。

For any sign s=±1, rational α, actual
 s M_bc≤ s center(Q)+Σ_j α_j(bound_j−center(S_j)) + ε ||sQ−Σ_j α_j S_j||_γ,
 bound_j=upper if α_j≥0 else lower.
This uses prior actual residual ball and independently proved true source means; no new target inverse computation. Exact Gram built directly by intersecting sparse **original source polynomials**, not old transformed high source residuals. SLSQP float proposal only; round coefficients 1e−12 then verify full norm²/support by Fraction and outward rational sqrt as prior proof. No probability independence, no claiming joint matrix on new target.

Final exact interval stored as rational strings in M_BC_EXISTING_SOURCE_PRICE.json, outward decimal convenient display:
 **M_bc ∈[−.000134969574027,+.000137808907708].**
Positive-direction residual norm .000393811239907, negative .000393807279705. Improvement over g4 baseline ~.15%, because projected overlap with existing physical directions is very small. The old signed dual forms helped price old source intervals/ρ ball; no new cross with M_bc in high residual inverse forms proven. Directly augmenting old full source-aware inverse matrix for a new M_bc column would require new target RHS and high-rank rows/cross corrections; deliberately stopped. The combination route above does not require those new large graphs.

## 3. Reproducibility and boundary

Script bc_existing_source_price.py reconstructs frozen Q, validates old source Gram and centers, verifies exact support. M_BC_EXISTING_SOURCE_PRICE.json includes actual exact endpoints, complete rational coefficients, source intervals, source centers, norm data, and input archive SHA. Runtime ~8s mathematical arithmetic on restored sources, no physical run. Before support, the initial numeric optimizer detected zero variance source direction (exact stationary sum); rerun excluded it by exact zero check, no outcome-driven source change (zero direction tautological). Ancillary direct Q reconstruction reuses the earlier small pure math script only.

Result still straddles zero; no actual M_bc sign or original frozen h=.004 direction order. h*|F′|≤~1.103e−6 from this static upper alone, much above h² true curvature scale~3.56e−9; signed memory/time propagation still independently unpaid. Local R3 source optimization weak benefit; recommend stop and focus actual critical b,c propagation/physical normalization. No Gate D pass.
