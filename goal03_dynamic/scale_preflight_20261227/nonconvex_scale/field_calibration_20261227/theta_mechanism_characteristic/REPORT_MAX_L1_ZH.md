# 原 A 相机五帧的实用 Gaussian 方向分解：max-L1 离线设计
仅在已冻结 Gaussian 数学锚点开展；不是 interacting outcome steering。原相机3复模、五帧不变，频率皆源-only 候选。真实 interacting 数据和确认集未打开、没有物理采样。旧两测试与四测试冻结结果保留。

## 通用 neutral 2|2 残差构造
原 source 的 W_A^⊥ 公式可推广到任意两个二阶 Wick eigenfunctions U,V。若含相反模的一对，先减去 Gaussian 常量，raw 方向差因平稳性不变。双 resolvent 恒等式有直接端点项 W'(0) 乘 F(u,v;t)，故以来源相同的 OU 滞时滤波消去所有二阶时间齐次局域插入。剩余二阶项的双 L1 配对由 Gaussian self-adjointness 抵消，仅需 signed current:
 W^⊥=2Σ_ℓ G(u,ℓ,v)^⊥[⟨P_ℓ L1 V,(J·∇)U⟩−⟨P_ℓ L1 U,(J·∇)V⟩].
物理坐标基 p,J=-a,M,c 的 L1 已由 source 三场表给定；unit J 的 Gaussian solenoidal 三角核为 (w_i²+w_j²+w_k²)/(w_i+w_j+w_k)−w_i。二次 product 的 L1 = F_i X_j+F_j X_i+2m_D X_{i+j}，Wick 只给三次项与一次 contraction。按 Wick decay label=(degree,Σ|k|²) 投影；互补 momenta 多重度 factorial×covariance 直接 contraction。等率时用严格 confluent G 公式。纯数学代码 independent 重现 source 原始 αβγδ 三个滞时所有分量，60位 interval 差绝对≤1.4e−59。实现以 R=5 截断为 Gaussian 锚点（selected 四条读数内部支持均不需要更大球；不声称所有候选在任意 UV limit 同一）。

## 候选与固定 LP
枚举 ±原 A 三模所有 neutral 四元多重集，14种 2|2 partition（交换、共轭等价），另原 radial 三壳×四 lag。跨模 filter lag2,3,4；Gaussian 方向响应非零结构27种。每结构固定频率网格 {1/4,1/2,3/4,1,5/4,3/2,2}，用已知 Gaussian covariance 精确有理 normalization；同一矩的响应行均只差 frequency^4/B 标量，故精确选最大者，较小者在 ℓ1 预算下被支配。保存全部7项 exact scales 及 raw response <1e−40 的近零结构。所有测试是固定 cosine polarization，与两测试相同 mathematically bounded reversal-odd construction；新增选中 partition 的7个精确符号 polarization 检查均过。
求 max v·l subject to nuisance^T l=0, ||l||1≤1；数值 LP 只提议其四个 support，随后 exact interval cofactor 实际验证。对偶证书 max_i |v_i−W_i y| 给全部27种源结构的 optimum upper（被支配频率同样受其限制）。这不是对所有可能非线性电影读数的全局最佳性。

## 最优四条及严格结果
|support|原 A 模划分|lag|frequency|
|--|--|--|--|
|7|radial mode(1,1)|4h|1|
|17|U=(-b,c), V=(-a,c)|4h-filter h|3/2|
|20|U=(-b,b), V=(-c,c)|4h-filter h|1|
|26|U=(-c,c), V=(-a,a)|4h-filter h|1|
其中 a=(1,0),c=(1,1),b=(1,2)。只使用同一三复模电影；后两是正确的跨模 radial×radial 方向差，不是额外实验。ℓ1 归一权重约(-.0331133,-.3140400,-.2763462,.3765005)。真实 source coefficient interval:
- Jp exact cofactor-null ≥.00020159714383164966；冻存有理 weights 的 coefficient ≥.00020159714383164977。
- J²/JM/Jc 冻存舍入残余各绝对≤1.845e−19。
- 27结构有限字典 dual upper .0002015971438316501，严格相对 gap ≤1.83e−15。
- determinant [-3.343324223560009e−11,-3.3433242235600075e−11]；σ_min≥.00025110048393083554，condition upper 63.37167083。
- 频率与权重全 frozen，有限精度实现的绝对 E test error 见 JSON。

与旧四测试 all-nuisance Jp 幅度1.227875449e−8 相比提升约16,418倍。现在保留旧两测试（未去掉 JM/Jc）的约80.7%主目标，同时将三个 nuisance 一起精确消掉。这是 Gaussian source 设计层面的真正实用性改善：旧四测试严重病态不是物理不可辨识性，而是过窄的读出多项式选择。

## 迁移不确定性支付
统一 entry response error η<σ_min/4≈6.2775e-5 时矩阵满秩仍有充分保障。对冻存 cofactor ℓ1 组合 l，实际有号 target lower
 |Jp|(v−e_p)−||u||₂(||w_round||₂+||(e_J²,e_JM,e_Jc)||₂)−|其他 signed remainder|−e_impl，
u=(J²,JM,Jc),e_q=Σ|l_i| |δA_iq|。统一 η 时 e_q≤η，三 nuisance 误差范数≤sqrt3 η；若 ||u||₂/|Jp|=1 且无其他费用，η<v/(1+sqrt3)≈7.3788e-5 已足够保留正 target。真实 interacting 仍未有该 response-entry certificate，此处只是明确需要多紧。实际 fixed drive 深入临界极限还需核对真实同窗、算符混合、局域/非局域记忆和片段响应。无 θ 或 Gate D 声称。
