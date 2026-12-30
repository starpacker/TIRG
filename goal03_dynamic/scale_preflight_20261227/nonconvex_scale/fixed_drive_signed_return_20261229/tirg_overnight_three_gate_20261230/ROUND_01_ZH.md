# 三关并行夜间解析轮 01（2026-12-30）

**Gate D OPEN。** 原零场、原固定主动驱动、原连续稳态、原相机与帧距不变；零新增物理积分，无 confirmation。按照22:37新指令，三条证据线同时推进。以下三个结果的结论与假设严格区分。

## Gate 1：绕过尖谱边界时间连续性困难，证明有限最优端点控制存在一致实际降幅

35405ef 已建立局域真实残差在任意固定时间窗不能完全抵消，但条件可预测性未闭合。此处通过两段不同的确定性最优 ramp 比例，**精确消除所有四次未知残差**，只检验真实线性主动 curl 项。

实际平稳 b=-9KX-tau X-PX^3/18+aP|DX|²。取 H 全非零模，I_full,0/V≤(1/2)E∫||u||²，v=theta(t)e0，u=theta'e0−theta Db e0。记 Λ=−E<e0,Db e0>，k²=E||Db e0||²，实际均匀矩给 k≤C，正则慢候选 Λ≥.098 给 k≥.098。在固定有限 [0,T] 上，确定性最优 ramp theta(t)=sinh(kt)/sinh(kT)，其成本 J=Λ+k coth(kT)（直接完成平方或解 Euler 方程；k→0时线性极限）。此前无限时间确定性成本是 Λ+k。

变分残差 F=theta' A−theta B，其中
```
A=P_H(Db*−Db)e0=2a KX ,
B=P_H[L(Db e0)+Db*Db e0] .
```
取上轮光滑局域测试 M_z，真实线性测试 L_z=M_z(A)。5e4a929 的小波包 phi_R 及一致 KL 移位可直接用于线性测试：沿 phi_R 移位 L_z 增量为 2a M_z(Kphi_R)，绝对值一致下界 l>0（盒 D 与 phi_R 谱系数同号，物理波数下界正，固定 a 非零）。对任一 x，L_z(x) 或 L_z(x+phi_R) 至少一个绝对值≥l/2。二元 KL 转移得真实原平稳 E|L_z|≥l0>0，与体积无关。此步不需要高阶 UI。

此外原实际 E|M_z(A(X_s)−A(X_0))|≤C(s+sqrt(s))：漂移测试将 K 移到 h_R 上，由 Kh_R 非归一化 L1 一致、真实 b(x) 二阶矩一致；噪声测试的方差 ≤C s，由 V^-1∑ a_test(k/R)^2 |k/R|^4 一致。故真实 Markov 半群 P_s 有 E|P_s L_z−L_z|≤C(s+sqrt(s))。

取固定 0<t1<t2<T，微小 δ>0 满足 t2+δ<T。固定非负 f(s)∈C_c∞(0,δ)，∫f=1。定义两个不同起点 t_i 的脉冲权重 f_i(t_i+s)=f(s)/theta(t_i+s)，其他时刻零。两段真实条件预测量的分布可用同一个平稳初态 x 表示：
```
J_i(x)=∫ f(s)[r_i(s) P_s L_z(x)−P_s M_z(B)(x)] ds,
r_i(s)=theta'(t_i+s)/theta(t_i+s)=k coth(k(t_i+s)).
```
两者**精确相减**：
```
J_1−J_2=∫ f(s)(r_1(s)−r_2(s)) P_s L_z ds .
```
因为 r_1−r_2>0，k 在上述紧区间，取固定 t_i 后可取 δ 足够小，使 E|P_s L_z−L_z|≤l0/2。由 r_1−r_2 的一致严格下界 d>0，
```
E|J_1|+E|J_2| >= E|J_1−J_2| >= d*l0/2 .
```
因此至少一段存在跨 R 一致下界的真实预测量。用 35405ef 的实际 sign(J_i) 空间卷积方向、权重 f_i，构造适应零端点脉冲 w_i，交叉项 A_i=−E|J_i|，控制二次成本 B_i≤C(T,δ) （固定 T、k 紧区间故 f_i 及导数一致，G_i 空间 sup 导数一致，真实 X^4 和 |DX|² 界）。优化系数 −A_i/B_i 得
```
I_full,0/V <= [Λ+k coth(kT)]/2 − c_T,      c_T>0 uniform in R .
```
这首次直接保证有限最优确定性端点 Fisher 控制的**热力学极限一致实际下降量**，无需证明原四次非局域残差的局部时间连续性。不可把它冒充优于无限确定性成本：c_T 可能随 T 变小，仍需证 c_T> k(coth(kT)−1)/2，或另外证明无限指数 ramp 的真实下降量。也尚未将控制精确加权转移到每一临界切片。故既有 .0307025683 力方差门槛未改，原恢复/真 ξ 第一关仍 OPEN。此证书严格支付的是此前“有限窗一致可预测量”的缺口。

## Gate 2：共同相机模式剥离后的条件 Hermite 比较

原相机 A/B 各共用 a,b 两模五帧，记 S（shared）；各有第三模 c_A 或 c_B 特有五帧，记 E（extra）。独立原圆对称 Gaussian detector whitening 后，实际 X=(S,E) latent signal U=epsilon X（epsilon→0 假设供临界应用），原时间 reversal 保持两组。令 p,q full density，p_S,q_S common density。精确
```
I_C = I_S + D_C ;    D_C= E_{P_S} KL(P_{E|S}||Q_{E|S}) .
```
所以 I_B−I_A=D_B−D_A 无共同项干扰。在原 R3 单盒条件认证，D_B−D_A≥0.563858885 μnat，故 D_B≥该下界，是真实额外通道的信息贡献（仍限定同原稳态单盒统计条件，非跨尺度）。

对一般 actual regular shrinking-signal family，沿用 53ddc39 每固定阶 E||X||^p 一致与 norm truncation 保持空间对称，先在 ||X||≤epsilon^-1/2 的中心事件条件化。其余权重 α 为任意多项式小。**不仅 full KL 主项，full KL 与中心 KL 的差亦可加法超多项式小**：上界混合凸性加尾耦合；下界 D(P||Q)≥(1−α) D(P_c||Q)−h(α)（熵链式），且
 D(P_c||Q)=D(P_c||Q_c)−E_{P_c} log[(1−α)+α q_tail/q_c]。
在 ||y||≤epsilon^-1/4 中 p_c/q_c 有界，log(1+α q_tail/q_c)≤α q_tail/q_c 的积分 O(α)。外部由 q_tail≤Gaussian density maximum、q_c≥gamma exp(−Cepsilon²) 给对数正部 ≤C+||y||²/2，中心信号有界令积分超多项式小。common marginal 同证，故增量 D_C 的中心化误差也是任意多项式小，未偷换共同边缘量。

在 Gaussian product gamma_S gamma_E 中写 p/gamma=1+α_f、q/gamma=1+β_f、common counterparts α_S,β_S，d=α_f−β_f，d_S=α_S−β_S，d_perp=d−d_S。精确条件密度差
```
r = p(E|S)/gamma_E − q(E|S)/gamma_E
  = d_perp/(1+α_S) − [(β_f−β_S)/(1+β_S)] d_S/(1+α_S).
```
在 central detector ||S||≤epsilon^-1/4，分母 1+o(1) 一致。原空间平移使 extra latent 均值零，且 extra 与 common 的任意帧二阶交叉协方差严格零。中心 norm 截断保留这些选择规则。条件 q latent 的 Gaussian weight 为 exp(U_S·S−||U_S||²/2)。Taylor 到一次，均值项/交叉项消失，由三阶 moment 控制余项，得
```
||E[U_E | detector S]|| ≤ C epsilon³(1+||S||²),
E[||U_E||² | detector S] ≤ C epsilon².
```
余项指数因有界中心 signal ≤sqrt(epsilon) 及 central S 而一致；用 Hermite 正交与高阶中心有界性，得 uniform central
 ||q(E|S)/gamma_E−1||_{L²(gamma_E)}≤C epsilon² .
因此在 Gaussian L²
```
| ||r||_2 − ||d_perp||_2 | ≤ o(1)||d_perp||_2 + C epsilon² ||d_S||_2 + O(epsilon^N).
```
尾 S 或 E 对这些 L² 积分皆超多项式小：中心信号 bounded，Gaussian ratios ≤exp(C sqrt(epsilon)||y||+C epsilon)，条件 ratio 不依赖 S 的额外恶化。用非负 KL integrand q_cond [p_cond/q_cond log(p_cond/q_cond)−p_cond/q_cond+1] 在中心 detector 区域二阶展开、尾 Gaussian bound，得 D_C=(1/2+o(1))||r||²_2+O(epsilon^N)（中心化误差亦已支付）。

令 K_perp,m 为 53ddc39 reversal tensors degree≤m 中至少一个 extra index 的平方范数和 /n!；K_S,m 为仅 shared index 的和，由 Gaussian Hermite 正交且 d_S 与 d_perp 正交。截断高阶余项 O(epsilon^(2m+2))。结论：
```
D_C <= C (K_perp,m + epsilon^4 K_S,m + epsilon^(2m+2)).
sqrt(2D_C) >= [(1−o(1))sqrt(K_perp,m) − C epsilon² sqrt(K_S,m) − C epsilon^(m+1)]_+ .
```
若 sqrt(K_perp,m) >> epsilon² sqrt(K_S,m) + epsilon^(m+1)，则 D_C=(1/2+o(1))K_perp,m。这个结果专注新增第三模的真条件信息，不需要对占主导的共同基线做数值相减。实际 cross-scale K_perp 尚无严格幂律，不能因此宣称 I_A<I_B 跨尺度已经通过。

## Gate 3：共同二模对两个非零独立信息指数的严格排斥条件

原 shared a,b charges 线性独立，半平移同时翻号。直接有限整数充电计数（序列有序，帧号尚未展开）：
| degree | common | A total | A extra | B total | B extra |
|---|---:|---:|---:|---:|---:|
|1|0|0|0|0|0|
|2|4|6|2|6|2|
|3|0|0|0|12|12|
|4|36|114|78|90|54|
|5|0|0|0|360|360|
|6|400|2820|2420|2040|1640|
二阶时反全部为0；extra 列系 total−common，严格不把允许 charge 当非零系数。

若实际同一临界族指数存在、I_S∼R^-θ_S、D_C∼R^-δ_C（允许 infinity），则非负性与链式法则给 exact θ_C=min(θ_S,δ_C)。所以欲 θ_A>θ_B，必须
```
θ_S >= θ_A > θ_B = δ_B
```
且 δ_A≥θ_A。若 shared 其任何真实可测 reversal tensor 的指数早于 A 的目标指数，A/B 的新增模式如何设计都无法拯救目标。举例，在实际固定 raw detector convention 且 eta_stat>0 下，若允许的 shared 四阶真实纯 J² 幅度满足 R^(-2 omega_J+o(1))（必须独立证明，非 bare finite-R 系数），则 θ_S≤4 eta_stat+4 omega_J。若所宣称 A 的真实 Jp 指数是 4 eta_stat+2(omega_J+omega_p)，而 omega_p>omega_J，则两者矛盾。该 shared obstruction 不依赖 A 额外 c_A 是否存在精确抵消。当前 bare pure J² 的严格有限 R 结果在完整 A 的 b,c_A 切片，**不得偷换成 shared a,b 的非零结果**。下一步应直接判定 shared-sector 的真实系数以及其跨尺度与物理时间归一化，或证明其足够快衰减。固定相对 detector 噪声时不能使用此 shrinking-signal 幂公式，但 exact chain obstruction 仍成立。实际 z、Jp/J²、两 θ 仍 OPEN。

## 验收

Gate 1 实际有限最优端点 Fisher 成本一致降幅已证；无限最优成本降低量、实际恢复抵消与 ξ 仍开放。Gate 2 原 R3 额外通道有严格条件性正增益，跨尺度实际条件 Hermite 系数开放。Gate 3 新增 shared-sector 必要排斥判据，真实指数未成立。不启动 Phase04。