# Actual A moment dual 的 fixed uncertainty robust LP 和独立 empirical consistency 附录

原 W=f=X_aX_c,h=X_-b²、six grouped Gaussian Poisson trails、same original physical cameras；全部六份既有 unordered static raw receipt SHA 核验。训练另一 fine root，held coarse/fine 独立评估；full cube orbit 12 distinct orientation 为数学不变性 average，不是增加原实际相机预算。无新物理采样/确认，无 actual population 或 Gate D PASS。原 RMS 与未加 uncertainty 的 L1/direct LP 两个 archive 不覆盖。

## 1. Fixed uncertainty nominal version
给 empirical stationarity constraint m，预先固定每个 coefficient 的 uncertainty ε_i=2×training chain jackknife SE(m_i)+|training coarse−fine m_i|，无阈值膨胀。LP 直接优化 max lower / min upper：
 lower=α·m−Σ_i ε_i|α_i|−E|r−αT|−E rφ；
 upper=α·m+Σ_i ε_i|α_i|+E|r−αT|−E rφ。
这是线性凸目标，coefficient 按正负变量拆分；HiGHS double numeric optimum，而非 exact rational solver。Training only fit α independently each side；held 保留 α、用 held root independent nominal ε，不能将这些 SE 当严格 CI。另用 LP 检查 finite empirical moment interval feasibility for signed d∈[-1,1]（sym empirical measure）。

12 training cases（single/orbit各6）10 feasible, 2 infeasible（R4 train root1→held root0 两 modes），24 sides 20 finite, 4 unbounded，较原未加 uncertainty 16 unbounded改善；fixed ε 不扩大。20 finite max primal residual9.89e−17，solver primal-dual objective difference1.43e−19。Held finite pairs全部顺序正确，无原先反序。All88 rows,24 optimal status and12 feasibility records保留。

Fine cube orbit robust two-sided:
R3 held0 [+1.11784e−6,+2.35903e−5], held1 [−5.07645e−6,+1.56123e−5].
R4 held0 infeasible training (no interval), held1 [−9.52855e−5,−5.88235e−5].
R5 held0 [−1.65559e−5,+4.43736e−5], held1 [−6.33807e−5,+4.57606e−5].
Independent same-root additional nominal 2-chain-SE signed endpoint fee 后，10 finite fine pairs（含single）0/10排零。R4 orbit held1 最接近，additional upper +2.39082e−7，仍跨零。不得挑有利根或改变 W。这个 uncertainty box 不是总体 CI；即使点区间不含0，也不是 true stationary expectation proof。

第一次 deterministic run 在完成R3后因 top-level temporary variable m overwrote Gaussian mass 而退出；partial R3 JSON/log单独保留。修复变量名、重新计算所有 read-only data，完整 R3/4/5 run 成功。没有重购物理状态或修改任何 raw data。

## 2. Engineering consistency 附录，不覆盖 fixed ε
对 training/held各自，empirical+ law 与其 R reflection mean 为 M_emp。其 signed parity function 满足 |d_emp|≤1，由实际 empirical+的 odd T_i mean m_i^emp 得到 E_{M_emp} d_emp T_i；Fokker-Planck stationarity m_i^stat 在有限步/有限样本不必与其相同。另设 ε'_i=ε_i+|m_i^emp−m_i^stat|，保证 empirical direct parity measure 在所有区间内。此 floor明确使用 direct empirical odd moments，不能解释成对真实总体的独立置信区间；仅作工程一致性诊断。权重仍只 train other fine root，held 独立 floor评估。

结果12/12 training interval feasibility，24/24 robust sides finite，solver max primal residual2.26e−17、objective gap4.34e−19。48/48 held individual upper/lower weight intervals 含 direct empirical signed target；每对 mixed lower/upper 必含且顺序正确。所有12 fine paired intervals跨0（single/orbit各6），例如 cube R4 held1 [−1.59231e−4,+6.17574e−6]，direct empirical target−1.35722e−4。即使引入 engineering-consistency floor也无符号证书。这证明其所要验证的 finite empirical feasibility，而不是 actual physical rate；stationarity mismatch 因有限样本、finite-step、finite burn均可能，未区分成因。

结论：robust interval消除了大部分 empirical unbounded 与全部反序，engineering floor使全部LP feasible并严格包含 empirical direct target；真实物理符号、uniform mixed p normalization 仍需 verified moments而非继续调经验 ε。Gate D NOT PASS。
