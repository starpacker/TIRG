# 固定相机预算下的指数鉴别：非零固定点投影排除“额外 δ”

**研究判据而非实际 M1 的 θ 证明。** 本页接续同预算 E 壳层选择与已核验 UG 梯度逃逸。真实三维动态 RG 的带符号投影极限仍未建立；冻结确认集不动。

## 1. 有界特征函数见证避免高阶矩尾部的伪零

在相同有限帧数下，记标准化无噪相机的正反路径边缘差为有符号有限测度 Δ_b=Q_b−Q_b^rev。给定欲检验的驱动阶及 RG 速率 e_b=b^{−mω}。若 e_b^{-1}Δ_b 弱收敛（对有界连续函数）到非零有限有符号测度 Λ，则真实独立 matched Gaussian detector η_b 的协方差 Σ_b→Σ<∞ 不可能制造新的正衰减指数。因为 Fourier 变换对有限测度是单射，存在一个有限实向量 k 使 Λ̂(k)≠0。观测加噪后差的特征函数满足
  E_+ exp(i k·Y)−E_- exp(i k·Y)=exp(−kᵀΣ_b k/2) Δ̂_b(k)。
取相位旋转后的余弦测试（|f|≤1），其期望差下界 c e_b。由 Pinsker，真实边缘 KL ≥ c² e_b²/2。这是一个固定有界统计量，不依赖越来越多的拍摄通道，也不假定高阶矩一致可积。

若同时具有真正的 L²/χ² upper（例如 |D(Q_b||Q_b^rev)|≤C e_b²），便严格得到 θ=2mω。若仅有此 lower，至少排除额外更快衰减 δ>0。反过来，要证明 θ>2mω，就必须证明整个归一化 signed projected path law 在领先阶趋零（不只是某几个 power/correlation witness），并找到次领先非零投影和它的 RG 速率。有限 b 的一次排零证书不自动支持固定点非零极限。

高斯噪声非奇异仅用于说明不会破坏有限 k 的 Fourier witness；若 noise 随 b 发散、信号没有固定 SNR，则上述条件不成立，可能是测量资源变化而非内禀 δ。

## 2. 对相机 E 的独立检验及反例意义

E 与 B 均有奇数中性 triad，E 在 Gaussian 参考的一阶 score 为零，且 E 的 instantaneous cubic skew 在任意保持 S3 的真实相互作用模型严格零。此前猜想是这可能保护整个领先 RG source 的观测投影。但新精确 Wick 结果在 E 的同三个复数通道上：
  f=X_{−E0}, h=X_{E0}² X_{E1} X_{E2}
的五次跨帧 moment 于 order u g 恢复，一阶当前系数 C=432(m+48)/[5(m+12)(m+30)(m+36)]>0，pairing D=2C/(m+18)^4。至少 R≥3 的 Fourier 空间，非零 hidden modes 已全部覆盖；独立 R2/R3 逐词枚举核对，R3 25,491 quartic words。冻结 Gaussian 工程质量 2.90781458，原帧距 .004，ug 有号 coefficient=1.92349865051297e−8，且 m≤6 时所有正 lag 非零。高阶 moment 的存在说明归一化 projected signed measure 不恒为零；若要用在 RG 极限，仍需非零极限及 tail regularity，或从中挑一个固定 characteristic witness。

这排除了“等壳几何或 Gaussian 三次响应禁戒本身足以得到同 m 的新 δ”的论证。在 u* 小而非零且弱展开一致的 ε 邻域，形式上 u*g 是普通 g 阶振幅而非新 b 幂；在 actual d=3 不能把 perturbative nonzero 自动外推为 fixed-point 非零。明确保留这一条件，不宣称 θ 已确定。

## 3. 哪一种选择规则才可能给新指数

设领先 RG time-odd source A_*，在共同动力学固定点两相机 C1,C2 观测预算相同。在固定点律上需要证明 C1 投影 A_* 非零，而 C2 投影**整个领先 A_*** 为零；C2 的首个非零项来自具体的次领先 RG operator/混合或在固定点消失的观测纠正，且依旧是同一个 microscopic 驱动次数 m。此时可检验 δ_C2>δ_C1，不是通过换成 g² 得到 4ω。若实际相机只有不同第一可见驱动阶数 m，其指数差可以由 2mω 解释。

M1 现有固定点有限周期立方盒；不能未经证明把无限空间连续旋转对称性移给立方 torus 观测，周期几何在 L/ξ 固定时仍存在。微观场 inversion 与某 translation 配合得到的奇阶全禁戒是真正 exact symmetry，但它同样限制所有尺度和所有 u，只改变 m，不能单独给 same-m δ。E 的 ug 恢复正是一个实质反例。

**因此当前最合理的实证路线：** 先把 frozen B 的真实有限 lag weak onset 和实际有限 drive KL 审计封闭，再用固定点投影算符计算或严格缩放，检验标准化 J_C 是否有独立正幂。不能因局部符号通过就宣布新信息临界指数。若所有允许阶数及 leading RG 投影都符合 2mω，应明确降级核心独立指数主张，而不是增加相机或调噪声包装结果。
