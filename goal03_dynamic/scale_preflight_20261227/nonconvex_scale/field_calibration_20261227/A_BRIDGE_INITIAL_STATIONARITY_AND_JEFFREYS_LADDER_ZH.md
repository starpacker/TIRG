# A 五帧：初态 Poisson 控制与避免直接正反密度相减的 Jeffreys upper ladder
2026-12-28 上海。独立校准共轭场 R5 true finite-active stationary continuous model；原实际相机 A、detector noise、五帧 .004 engineering gap 保持不变。前置 .04 仅利用实际平稳性数学传播恒等式。以下全部 Gaussian OU reference nodes/bridges 是数学积分，不是实际物理轨迹；实际漂移只评估 Girsanov integrand，实际初态用旧已批准无序静态快照，收据 SHA256 不变，无确认集访问。原零场 discrete MH 仍独立。

## 1. 初态问题：先把真实固定参考密度的差确定性积分
完整五帧 reference conditional p0(y|x) 在原 152/根全部旧静态初态上直接解析 Gaussian 积分，不再用四个初值估算整项。前后方向同一个 obs y/reverse y，shell OU reference 仅按另一根旧静态 drift/variance 校准。定义 H0(x)=p0(y|x)−p0(reverse y|x)。对 stationary real L=L0+δb·∇，有精确 identity
    Eρ H0 = Eρ T0^smax H0 + ∫_0^smax Eρ[δb·∇ T0^s H0] ds.
因 Eρ L T0^s H0=0；不是把实际静态分布换成 reference。reference gaussian reversible，T0^s H0 渐近均值为零。真实 δb 与 Gaussian propagation derivative 解析，smax=1，数学时间64节点 nominal；实际静态总体和时间离散误差未成。
R5 两根、同一数学 node0、relative to 固定数学 reference density:
|根|direct p0 差|stationary Poisson 差|direct chain SE|Poisson chain SE|
|---:|---:|---:|---:|---:|
|0|−.016624|+.003850|.046836|.006150|
|1|−.038389|−.008458|.121515|.012628|
真实初态 reference 差的 nominal chain noise 降约 7.6–9.6×，但估计仍未足够精确；两根符号不一致，不能当 A 真实差。

## 2. 数学条件桥初态抽样改为严格有限旧记录 importance sampling
设每个旧静态 record 上 reference 正反 conditional likelihood a(x),b(x)，其152-record全积分 m_a,m_b 已知（只在此有限经验分布）。用 π(x)∝a+b 的固定分层随机初态抽取旧记录（不获取新物理记录），同一个 x 用配对 Gaussian reference bridge。估计
    d_emp=m_a−m_b+(m_a+m_b) E_π[ a/(a+b)(E L_F−1)−b/(a+b)(E L_R−1)].
对精确 mesh action 权重 expectation，初态重要性代数无偏于给定有限经验总体，数学裁剪/离散误差另计。只抽8个旧记录，12 个数学 reference replicas/每x。该方案在 R5 node0 的 finest h=.001 正反差仍噪声很大：两根 baseline-controlled −.1674、−.2844（relative to math ref），MC SE .1401、.2043；stationarity baseline variant −.1469、−.2544。完全不足以判断实际总体 numerator。没有把分层抽样间方差称为严格 SE（每层单抽）；按数学 antithetic pair 内方差评价 reference MC SE。
进一步对同一 node0、全部152旧记录完整算真实 conditional Gaussian Jensen lower integrand，以改进 baseline。两根 forward/reverse 名义平均 reference ratio: .354537/.356958 和 .274970/.278026。Jensen lower 之间差不是 actual likelihood 差（Jensen gap 可不同）。这一次全旧记录积分仅是条件数学下界的 empirical average，不能认证真实连续 stationary population。固定 γ=2.7（参考权重的量级控制，不由新签名选择），以 p0 exp(J) 做共同 baseline，残余 L−γ exp(J) 上做分层抽样；即使 J 是数学近似，baseline 精确积分后相减加回不导致该控制本身额外 bias。

## 3. 时间反演与 A-hidden reflection 的数学 Gaussian coupling，负结果
保持同一个初态 x 与 Gaussian bridge conditional marginals；先构造精确参考 covariance C（真实物理数据均未参与），S=C^{1/2}，J 为只反转观察区间的正交 involution（预段保持）。Procrustes optimal orthogonal O=sign(SJS)，令 forward ξ=S z，reverse ξ'=S O z；对 A-invisible reflection variant 再乘 retained Fourier sign −(−1)^p_x，各方向 marginal covariance 完全不变。确定性 covariance 核验 ≤3.8e−16。此为数学积分 coupling，不变实际 forward/reverse physical model。
.001 mesh 两初态/根、16 reference replicas 后的 signed log action difference SD：
|根|same-time|time-reversal|A-reflection×time-reversal|
|---:|---:|---:|---:|
|0|.177|.890|2.295|
|1|.179|.769|1.405|
MC signed weight SE 同序约 .208/.615/.701 和 .439/.185/.383（两初态样本噪声很大）。**同时间 coupling 的 log difference 明显优于天真反演 coupling**；不选时间反演以事后某一根 MC SE 变小，不把 A 几何对称性自动当作条件 bridge 低方差证明。需要真正 sign mixture 的 stationary correction，而非把 hidden frame flip 变成一个新物理实验。

## 4. 新的非负 full-movie KL upper ladder（回避直接极小分子相减）
对每个真正电影 y，令 z 是数学 reference Gaussian innovations，F(y,z)=∫ρ(dx) p0(y|x) L_F(x,z;y)，R(y,z)=∫ρ(dx) p0(Θy|x)L_R(x,z;Θy)；每个 z coupling 的边缘 reference bridge 必须正确，因而 E_z F=p(y)、E_z R=q(y)。E_y p=E_y q=1，q(y)=p(Θy)，完整五帧的 actual direction KL 是半 Jeffreys divergence。因为 j(f,r)=(f−r)log(f/r) jointly convex（两个 relative entropy perspective 之和），有
    I_A ≤ ½∫dy E_z[(F−R)log(F/R)].
无需直接估计极小 signed numerator，也不需对 q 作 pointwise subtractive lower。Initial static label 必须先按真实 ρ 边缘化，避免付不可见 initial label KL。通过将 m 个数学 latent replicas 聚合，
    F_m=(ΣF_i)/m, R_m=(ΣR_i)/m,
有任意 m 的严格结构上包 U_m=½∫ E[(F_m−R_m)log(F_m/R_m)]，嵌套整倍 m 的 U_m 不增（Jensen）。若适当统一可积，随 m→∞ 收敛到真实 observed KL。Antithetic pairs 可作为单个合法 block，块内不假定独立；块间使用独立 Gaussian innovations。另有
    0≤½(F−R)log(F/R)≤¼(F+R)[log(F/R)]²
由 tanh 的绝对值 ≤其自变量绝对值得到，可以配合先前 actual path RN clipping tail 做严格积分。若希望连续 m 的单调性，可用 all leave-one-out 子集的 Jensen。
在旧小规模 bridge pilot 中，仅取原4旧初态/根且16数学replicas，先把初态 label 边缘化，然后2、4、8、16 replicas 梯度：

|reference|node|root|保留 x label 的价格|边缘化并聚合2,4,8,16的非负价格（relative to math ref）|
|---|---:|---:|---:|---|
|Hartree|0|0|0.24091|[0.1642152, 0.0629894, 0.0599147, 0.0596189]|
|Hartree|0|1|0.055287|[0.0251621, 0.013358, 0.0114743, 0.0110783]|
|Hartree|1|0|0.015173|[0.0124315, 0.005214, 0.005146, 0.0039927]|
|Hartree|1|1|0.0084733|[0.0031442, 0.0018375, 0.0016845, 0.0001145]|
|shell|0|0|0.27562|[0.0306848, 0.0266439, 0.0230008, 0.0136564]|
|shell|0|1|0.25772|[0.1813047, 0.1389686, 0.1241189, 0.064704]|

非负价格有明显下降，但仍远大于想辨识的方向 KL 量级，且这些只是两个固定 mathematical y 节点、很少旧静态初始记录的 plug-in，不是严格总体或 y 积分，也不能从有限数学 replicas 的经验 F_m/R_m 直接声称完整 upper。真正可行路线需解析或条件化边缘化主要方差（尤其初态、桥全历史），并用实际 Lyapunov + 局部 log RN tail + Gaussian quadrature 确认证书。

Gate D 未通过。未改变实际模型、相机、噪声、帧距和接受准则，也未购买实验。继续优先真实 A 紧上界而非更多 B 局部见证。

## 5. 完整旧静态 Jensen baseline 分层 pilot
- root 202612271151: node0 .001 mesh, baseline-controlled signed ratio -0.127117, math MC SE 0.0963814, stratum descriptive SE 0.0862579.
- root 202612271152: node0 .001 mesh, baseline-controlled signed ratio 0.0721483, math MC SE 0.213237, stratum descriptive SE 0.196891.
仍不确定 signed numerator；保留，不依据此值选择相机或 gate。
