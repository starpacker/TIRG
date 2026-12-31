# R97：固定读出与物理尺度联合极限——统一低信号定理及领先 Hermite 阶失效反例
2026-12-31。纯解析，承接原 frozen A/B 5-frame 观测几何及旧 R51/R53/R69；不读取新电影、不增加物理积分、不改确认集。前序 R83–96 临界稳态仍未证。本轮不是把数学弱读出当物理参数改动；目的是严格指出在真实临界族若存在时，定尺寸 observation-order 结论还缺什么才能推到 Gate D 的第三关。

## 1. 统一三角阵读出定理（只要求有限高阶矩，不需要随 R 一致指数矩）
设 U_R∈R^n（固定 n）是真实已白化的 latent movie 归一化变量；逆向为 ΘU_R，Θ 正交。观察 Y_R=ε_R U_R+G，G 标准 Gaussian，ε_R→0。设 d 是统一被保护的最低可能差异阶（所有 R 的 k<d tensor moment contrasts 精确为0）。定义 D_{k,R}(y) 为 Gaussian likelihood difference 在 ε^k 的 Hermite 系数，a_R=||D_{d,R}||_{L²(φ)}，φ 标准 Gaussian。若
```
sup_R E||U_R||^m <∞,  m≥4d+8,
a_R/ε_R →∞,
```
则真实观测 KL 严格满足
```
I_R = (1/2) ε_R^(2d) a_R² (1+o(1)).
```
这里 a_R 可随 R 趋0；上述相对阶层条件很关键。无需独立帧、Gaussian latent 或平衡态。即使无法证明 a_R/ε_R→∞，仍有所有低阶被保护时 I_R≤C ε_R^(2d)。

### 证明
省略 R 下标，取 L=ε^(-1/2)，以 ||U||≤L 截断，前/逆尾概率 δ 一致因为 Θ 保范数，δ≤C L^(−m)。混合 KL 凸性给
```
I ≤ (1−δ) I_main + δ I_tail,
δ I_tail ≤ 2 ε² E[||U||² 1(||U||>L)] = O(ε^(m/2+1)),
```
后式来自尾 latent 的确定配对 (U,ΘU) 和条件 Gaussian KL；因此相对于 ε^(2d)a_R²=ω(ε^(2d+2)) 尾误差 negligible。

主 latent 归一化条件分布 u，||ε u||≤sqrt ε。标准 likelihood kernel relative φ 为 exp(ε y·u−ε²||u||²/2)。其 Taylor 至 d 阶在 L^4(φ) 的余项范数可统一界 C_d ε^(d+1)||u||^(d+1)：对标量 ε||u||≤1 积分 Taylor 导余项，Hermite 导数乘 Gaussian 指数，所有固定 4 范数一致有界。取 latent 平均，利用给定矩界。截断改变任一阶 k≤d 真实 tensor moment 的量 O(L^(k−m))（归一化另有 O(δ)）；因此被保护的 k<d 可能出现的截断误差亦 O(ε^(m/2))。于是主观测的两 likelihood ratios p_m,q_m 满足
```
p_m−q_m=ε^d D_{d,R}+O_{L4}(ε^(d+1)+ε^(m/2)).
```
固定次数 Gaussian 多项式范数等价保证 ||D_d||_4≤C a_R。主 likelihood pointwise→1 且 p_m,q_m 均在 exp(±sqrt ε||y||±ε/2) 包围内（对每个可能 main u 的 kernel 直接界）。对 KL 的非负 pointwise 积分项：
```
p_m log(p_m/q_m)−p_m+q_m
=(p_m−q_m)² ∫_0^1 (1−t)/(q_m+t(p_m−q_m)) dt.
```
最后积分在 L²(φ) 趋向1/2，利用上述指数包围支配收敛。配合 L4 remainder 及 a/ε→∞，主 KL 为 (1/2) ε^(2d) a²(1+o(1))。若仅需上界，a 一致有界便得 O(ε^(2d))，尾同阶更小。

全 KL 的下界不能仅从 convexity 反向推出。对每个固定观测球 |y|≤B，尾 latent kernel ≤exp(B²/2)，由配方直接得，故全 p−q 与 main p_m−q_m 差 O_B(δ)，相对于 ε^d a_R negligible。全 likelihood 在固定球一致→1。非负 KL 局部积分项给下界 (1/2) ε^(2d)∫_{|y|≤B}φ D_d² + o(ε^(2d)a²)。固定次数 Hermite 多项式空间有限维，B→∞ 时单位 L² 球的 Gaussian 尾平方积分一致→0。因此得全 KL 的同一个首项。证明完毕。m 条件是保守充分条件，不宣称最佳。

## 2. 不需领先级支配的严格比较证书
固定任一纯 d 次 Hermite witness W。真实 E_P W−E_Q W = ε^d ⟨D_d,W⟩，所有低/高阶 Hermite 系数对这个 expectation 精确不贡献。若归一化 latent 至少 2d 阶矩一致有界，E_P W²+E_Q W²≤C_W，利用非归一化 Hellinger
```
(ΔEW)² ≤ 2(E_P W²+E_Q W²) H²(P,Q),  KL(P||Q)≥H²(P,Q).
```
因此 I_R≥ c_W ε^(2d)|⟨D_d,W⟩|²。对 A 保护 d_A=4，B 可用 cubic witness（d_B=3），如果共同 ε_R 满足同样有限矩条件且 B 某固定三次 witness 的真实归一化 contrast b_R 满足 |b_R|/ε_R→∞，则
```
I_A/I_B ≤ C ε_R² / |b_R|² →0.
```
这给 eventual A<B 的**充分真实条件**，不要求证明 A 最低度四的系数非零，也不使用任何代理高斯动力学。

## 3. 原相机物理归一化的临界含义（条件性）
若 genuine critical family 的相机低模物理幅度 R^{−(1+η)/2}，η>0，原工程坐标 X_eng=√R X_phys，固定传感器 noise/gain，则 ε_R=R^(−η/2)（常数吸收到 U_R），而 U_R 包含原真实五帧时间尺度。旧 R51/R53 的翻转/平移 charge 保护使 A<4、B<3 的差异度为0（只要相同 stationary/inversion symmetry 与原 camera geometry 继续适用），不保证实际领先系数跨尺度非零。
若再证明所需一致高阶矩、真实领先差异 a_C(R)∼c_C R^(-γ_C) 且 γ_C<η/2，那么
```
I_C ∼ (c_C²/2) R^−(d_C η+2γ_C),
θ_A−θ_B = η+2(γ_A−γ_B)        (d_A=4,d_B=3)
```
其中 θ 若按 R∼ξ 的 per-movie KL 衰减定义。固定错误率独立电影数为 Θ(1/I_C)：下界由 Pinsker/product KL，上界可用固定维度的当期领先 Hermite test，或其符号 witness 的方差界；更细常数需另做一致 CLT。此式明确显示固定工程探测器的真实 low-SNR 变化贡献 η，故不能直接把 R69 的数学 detector attenuation 指数当作物理 θ，也不能不控制 detector normalization/clock 就断言 θ_A−θ_B=2(Δ_E−Δ_σ)。若 γ_C≥η/2，后续高阶项的相对优势必须进一步验证；η≤0 时本 low-SNR 证明不适用。这里不假定实际系统已经达到该 critical universality class，更不调用任何确认数据。

## 4. 严格非交换极限反例：有限尺寸最低非零阶不必控制联合极限
取 Θ:x→−x（可嵌入任意帧反转的 odd subspace，非原物理模拟）。U_ε 支持 ±1,±2,±3，基础各质量 1/6。在正负 p_i 对分别加减 k w_i，固定 k=1/100，w=(5,−4,1)+δ(−2,1,0)，δ=ε^p，p>2。所有权严格正，逆向为符号反射。偶阶差异精确0；奇差异为 4k ∑w_i i^j。j=1 为0；j=3 为24k δ 非零（每个 ε>0）；j=5 为4k(120+30δ)→480k。故每个固定 ε 对应 latent law 的最低非零 degree 3，然而联合观测极限中 degree 3 项 O(ε^(3+p)) 比 degree 5 的 O(ε^5) 更小。latent 全部有界、Gaussian smoothing 的 Taylor 余项直到 5 阶一致，实际 KL 渐近由 degree 5 贡献 ∼常数 ε^10，**不是** ε^6δ²。这否定仅凭定尺度最早非零 Hermite 度就宣布临界指数的推理。实际 A/B 是否出现相对衰减竞争尚未证；这是数学反例，不是 M1 数据。

## 5. 对 Gate D 的实际界面
本轮解决有限尺寸观测 law 与联合物理尺度极限间的一项严格桥梁/否定错误推理。允许真实 θ 的充分条件现已清晰：真正临界族、冻结读出下归一化电影的矩控制、真实 cubic/quartic contrast 的相对衰减及高阶余量。同一真实固定 R3 IA<IB 仍有效，不能扩展为跨尺度 ordering。R83–96 的实际高低模反馈和临界性仍是首要瓶颈；没有新增采样，Gate D NOT PASSED。
