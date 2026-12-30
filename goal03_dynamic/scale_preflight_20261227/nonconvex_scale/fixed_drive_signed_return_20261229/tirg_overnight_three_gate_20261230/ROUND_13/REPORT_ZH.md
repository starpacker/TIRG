# 夜间并行轮 13：原真实 regular critical slice 的联合必要反馈强度 >.0332，冻结读出标度复核

**Gate D OPEN。** 新数值证书为实际原模型必要条件（不是由模拟拟合）：条件 hidden force 方差门槛 .0307025683→.0332；有限 R 开发的名义风险仍不是总体上界。本轮零新增物理积分，原三维固定驱动与 phase/gate 不改。

## Gate 1：第一次对全场 affine Fisher score 进行 coupled exact moment 认证

设实际正质量 regular slow critical slice，使用 ROUND12 真实 moment caps、score identities 与 affine bound。记 t=−τ∈[0,.234], Λ=τ+z/6≥.098，z=6(Λ+t)，m=q mean，G=gradient power，Y=Q−z²，j,b_* 为同一 directional score projection stakes。对 true D_force=V E_f[(b_q−E[b_q|q])²]，q-only 原必要式
```
D_force >= 2Λ²/(Λ+sqrt(Λ²+Y/36)).
```
假设 D_force≤D0<Λ，等价必要 Y≥144Λ³(Λ−D0)/D0²。使用 ROUND12 cap Q<59.38，可先截 Λ∈[.098,.171]（Λ≥.171 已直接给 D>.039），及 ROUND11 真 regular slow moment J0=Λ−m²/8>.025 可截 |m|≤1.1。其余 G∈[.344,.526]，Y∈[0,59.38]。没有假设实际 m 等于有限预检。

附 BigInt interval 分枝以五维盒 (Λ,t,m,G,Y) 直接保留：
- actual spectral dual j,g lower（512 conservative outward cells，每盒 λ、Y、G 只向上舍入），共享 true trace upper；J≤z−m²、g≤G。
- 真实径向 score residual Y upper（EPS 原 bound 及保留 G intervals 的 loose second bound），真实 stationary mean necessary `18aG=m(z+2J−18t)+M_r`，|M_r|≤sqrt((z−m²−J)(Y−4m²J))，对 J lower 嵌套 Cauchy envelope 已证明。
- 新真实 R=−PX³/9+aβ square, R²≤(2t/9)Q+(2/3)nz−(6−9a²)A_grad−(5a²/9)G²。径向 balance 给 L_grad=E X|DX|²=(9G−tz+Q/18−n)/a，故 A_grad≥L_grad²/G；另 A_grad≥20G²/81。R 与 X 配对 r_X=9G−tz−Q/18−n，真实 R²≥r_X²/z（Cauchy）。联立上下区间，不把某个盒中心当真实 moments。
- 对 α=1, λ∈{±.005,±.01,±.02,±.03} 的有限有理试探，ROUND12 式 D_force≥2[Λ+λ(aG+2tm)]²/(C+sqrt(AB))。各盒 C,A,B outward upper，numerator absolute lower；B01 使用 actual Lgrad identity 及 Wcross Cauchy，B11 使用实际 J_f≤a² W 上界和 R² 消项。即使某方向不能改善，也不损坏旧必要式。

结果:
| hypothesized D_force ceiling | verdict | visited boxes | max depth |
|---|---|---:|---:|
| .0310 | impossible |36|10|
| .0320 | impossible |78|14|
| .0330 | impossible |264|25|
| **.0332** | **impossible** |540|34|
| .0334 | not excluded |136|80|
| .0336 | not excluded |154|80|
| .0338 | not excluded |167|80|
| .0340 | not excluded |388|80|
| .03553 | not excluded in conservative 512-cell version |164|80|

.0332 的 540 boxes 中 affine score exclusion 6 次、Rgram 1 次；其他 radial/D/mean 等约束同一候选上联合使用。严格 rational all-leaf elimination gives **D_force>.0332** under the stated original regular slow critical slice hypotheses。纯 BigInt script 与正负输出保存；更细谱格与联合约束尝试未在本轮取得完整结果，不把未完成变成 PASS。相比旧 floor +8.13%。原 R5 deep heldout risk approx .03553 仍高于门槛，且本身也不是总体真 upper；原 R4 nominal .02793 小于门槛但同样不能用来排除大尺度 criticality。

一个 direct conditional necessary consequence 无需数值网格：若实际 D_force≤.03553（当前未证），粗 Qcap=59.38 已迫使 Λ<.171，于真 regular candidate 的 J0>.025 条件下 |m|<1.1。原已合法 preflight deep R4/R5 nominal m≈1.615/1.634，**若** 这些均值渐近保持且总体 D 也不增长，不能满足 regular slow criticality；但两项都没有跨尺度人口证明，严禁以 nominal 断言 M1 无临界点。

## Gate 2：原 equal-sensor comparison 的真实凭证与 fixed raw noise 限制

独立查看 immutable 35a4a94 的 FROZEN_SHARED_DETECTOR_PROVENANCE.md 与其原 sensor metadata 两个 R3/R5 记录：固定原 complex Fourier noise variance K=9: .0007476619160650642, K=18: .00043839161449976796, K=45: .0002236587457687685，五帧 engineering h=.004，两台相机共享 a,b 模、额外第三模同 shell K45。因此在同一物理 law/同一 escala 的 A/B 比较没有探头数或 noise variance budget 差异；可以严格共用相同两模 detector noise coupling。仅引用 metadata 所保存的**观测设计**，没有将 independent field-calibration 的物理 trajectories、SNR 或 r,H 当作原零场结果。

若真正原 fixed raw detector 的临界序列 physical ψ variance ∼R^(-1−η_stat) 而 raw coordinate X=√R ψ，则 fixed raw whitened signal amplitude ε∼R^(-η_stat/2)。两相机固定 detector budget 本身可能有不同的 attenuation exponent（A odd degree forbidden、B cubic allowed）。这不影响 same-R ordering comparison；跨尺度时必须将该 detector factor 独立结算。现有 matched R3–R6 观测 SNR 4.1109%、frame/τ 最大 5.6902% variation 是**独立校准静态有限盒审计**，非原真 critical sequence 的 equal dimensionless resource 或指数证据。原 R3 conditional A<B 不变；固定原驱动跨尺度排序仍未证明。

## Gate 3：固定 engineering frame 的独立物理时钟验收冲突条件

冻结 TIRG_ROADMAP.md §2.2 要求真实 τ_ξ 独立定标、每 τ_ξ 固定无量纲采样间隔。原 fixed engineering h=.004 对应 actual physical s_h=R² h。如真实固定 L/ξ 族有 T_ξ∼R^z，dimensionless actual frame separation s_h/T_ξ∼R^(2−z)。所以在**原帧距不改变**的条件下，若真实 z≠2 且指数纯幂成立，不能同时主张采样为固定非零比例的 τ_ξ。即使 z=2，仍须控制 prefactor/log correction/actual physical time ratio。该条件不应被“我们用了 .004 所以 z=2”循环论证替代。若 z≠2，需要按原 roadmap 的补充校准另行冻结，不允许事后重定帧达成 Gate D；本轮无改协议。

结合 ROUND10 真 B mixed curl 与 ROUND03/04 actual variogram inequality：只有实际 signed propagation、真静态 amplitude 与时标得到之后，θ_B/θ_A 才能作为同一固定点的可比量。固定 raw detector 时如果 leading normalized amplitude A=Jp, B=J 且四/三次 tensor 分别主导，则 θ_A−θ_B=η_stat+2ω_p（除非算符定义已经在真实 whitened readout 上含 η，勿双计）。还必须排除 ROUND02/11 的 **共同 a,b shared J² 竞争**；未由对称性消去。此次没有确立 z≠2 或 z=2，也没有通过原冻结 Gate D，保持 actual 判定 OPEN。