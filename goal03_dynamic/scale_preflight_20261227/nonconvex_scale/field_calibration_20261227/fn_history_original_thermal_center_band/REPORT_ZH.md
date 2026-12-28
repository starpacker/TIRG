# 原零场 R3：隐藏静态三角与独立物理 thermal observable 的严格联系及边界

原 continuous active r=u=1,H=0,g=.02,R3 123 modes，继承原真实稳态 source/矩证书及相关数值条件。无任何新物理、无确认、不从 A/B KL 比值定义 p，不使用独立校准盒。**严格结果是原单盒的真实静态物理 mass–spin covariance；不是实际非可逆参数 susceptibility，也不是 renormalized p_R 或 ξ 指数。**

## 1. 真实物理质量方向包含所有非零三角，不是一个可见闭合

对于真实物理局部质量 perturbation r_k，势 M_k=E_k=(1/2)Pφ²_k，F_r=−P(e^{ikx}φ)；真实 field perturbation F_H=P e^{ikx}。静态物理 thermal observable 的 mixed moment 对 k≠0 满足

Re E[X_{−k} E_k] = E[X_0 |X_k|²] + F_k,
F_k=(1/2)Σ_{p+q=k, p,q≠0} Re E[X_{−k} X_p X_q].

这在真实原 full field 是精确代数（无近似）；p=0,q=k 和反向给零腿项。对 k=b=(1,1,0)，S_L=Re E[X_a X_e barX_b] 是其中恰好一个 summand（两有序项 ×1/2）；对 k=c=(1,2,0)，S_H=Re E[X_e X_b barX_c] 同样。全部 cutoff 内 p,q 保留，未按物理目标筛选。K18 含78有序 pairs/17 orbit representatives，K45 58/17，所有 cubic neutral words 无相反对自收缩，因为 p,q≠0 且 k≠0。

为每个实际静态源 F_k 加实际恒稳零均值 Lψ，ψ 为 exact Gaussian inverse 按每 word ν^{-1}；保留 actual L 的二三次 terms 与比较中心 .824。原 signed g4 center、density L2 残差与原 orbit 权重精确；粗独立球已经给 F18∈[−.00138180,−.00021843]，F45∈[−.00028879,−.000008659]。再利用原 7959 verified band 新增两个 source columns，得到更强区间：

|原静态量|严格条件区间|
|---|---:|
|F18|[−.000941788749344,−.000702422692907]|
|F45|[−.000190757028282,−.000115528116723]|
|协作者 S_L|[−.000196970981182,−.000179649333668]|
|协作者 S_H|[−.000054014225625,−.000051551021102]|

故 S_L 对真实同号 F18 的绝对份额约19.1–28.0%，S_H 对 F45 约27.0–46.8%（端点外舍入、不是 KL 份额）。这不是宣称每个其它 triad 同号，而是表明单一选择的 camera-adjacent 三角只构成物理 full nonzero triangle sum 的一部分。

## 2. 真实常数中心的完整 mass–spin covariance

m_true=Eρ X0。将 **常数** m_true（而非每态瞬时 X0）从 field 方向扣除，定义静态 Cbar(k)=Re E[X_-k(E_k−m_true X_k)] = F_k+Cov(X0,|X_k|²)。精确构造 reference Y0=X0−.824, s_k=1/q_k，J_k=F_k+E[Y0 (|X_k|²−s_k)]，则 Cbar=J_k+(s_k−P_k) E Y0。构造两 J 与 E Y0 的 actual Lψ 三新 columns，原 band 8×8 joint；对原 tight collaborator power P18/P45 interval 的两个端点分别共同支持方向，不单独给 J 和 mean 两个独立误差球。所有 endpoint exact rational replay。

|真实静态量|严格条件区间|
|---|---:|
|E Y0|[−.00845050359525,.02784197277950]|
|m_true|[.8155494964047,.8518419727795]|
|Cbar18|[−.001516162292370,−.001204636697148]|
|Cbar45|[−.000303005635368,−.000209799397716]|

除以原协作者真实 P18 与 P45，各物理静态归一化绝对方向约 [0.02522,0.03177] / [0.01006,0.01453]；两者比值约1.74–3.16，不等同选取两个单三角归一化的1.66–1.91，且一个 R3 盒内不同离散 shell 并非 ξ 尺度扫。静态 Cbar 与 F 的区别是 **真实 zero-mode radial covariance**，其数值也不可忽略。令 X0 同态替代 m_true 将完全删除该项，是不同 physical perturbation，不允许当成 mean field compensation。

## 3. 真非可逆物理响应仍留有 inverse/field-compensation 债

真实 stationary score 在 A symmetric dissipative,T skew 的约定下 s_r=−(A+T)^−1 A E_k=−E_k+(A+T)^−1 T E_k，s_H=(A+T)^−1 A X_k。故普通真实 C_Xr=−Cov(X,E)+<X,(A+T)^−1 T E>，C_XH=P_k−<X,(A+T)^−1 T X>，真正保持均匀 mean 的 α0=−C_Xr(0)/C_XH(0)，然后将同一 α0 用于同 k 的 spatial field compensation，C_Xr^cal(k)=C_Xr(k)+α0 C_XH(k)。这些 true actual response inverse 项不是等时静态矩，也不是简单用 m_true 当 α0。Root 已严格证 R3 true gradient response symmetric SPD 但其 cross sign 不自动确定。

独立量级障碍：取 linear reference ψ=−X_k/q_k，actual Lψ=X_k−D_k/q_k。即使理想情况下选 physical field compensator m_true（没有声称等于实际 α0），直接 OU 响应 −(μX0−m_true)/q_k=0；真实 residual 仍由 R3 gap≥1 给 |χ−χ_trial|≤||F||₂||D_k||₂/q_k，F=−P[f(φ−m_true)]，normalized real f 下 translation 与 E||X||²≤4.37358222603 给 ||F||₂≤√4.37359。采用原 `base/density_history_filter/moments.json` 的 D4 norm（complex/real mode normalization under translation）上包，K18 ≈√.37617380198，K45 ≈√.22227416502，现有可用 worst-case correction fee 约.0612/.0206；远超 Cbar .0012/.00021 的尺度。此是可用上界过松（不是实际误差下界）。即使静态 covariance 严格负，也不能推出 true physical cross response 正号。需要直接 actual inverse signed estimate，而非进一步利用静态比率。

## 4. 精确回放

两独立新目录原 band matrix bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec，所有31,855,744 records/norm²与原保存值相同，旧原5列 baseline error²=.11938837794141469 逐式复现；7×7 nonzero source 和8×8 centered source exact inverse trials、rhs、matrix action 分开保存。独立无优化 replay 全部 exact direct/Gram、49/64 inverse Gram、7/8 residual norm、4/6单列支持，新增8个 covariance endpoint directions 逐项 Fraction 重放。无需重跑物理。原 dominance、D3 projected sign 不变。Gate D 未通过。
