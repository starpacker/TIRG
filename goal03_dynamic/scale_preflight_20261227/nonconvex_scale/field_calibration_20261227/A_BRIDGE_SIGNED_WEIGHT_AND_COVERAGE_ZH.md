# A 五帧参考桥权重的方差、精确 log-action 控制、匹配 reference 和全域覆盖价格
2026-12-28 上海。独立连续平稳共轭场 R5；冻结真实 detector、四段真 .004 gap 与此前纯数学 stationarity pre=.04。所有路径为**显式 Gaussian OU reference 的条件数学积分**，没有传播或购买实际物理轨迹；实际 b 仅在数学路径上作为 Girsanov integrand 计算。初态仍为旧已批准无序快照。没有开启确认集，也不混入原离散 MH。

## 1. 真实 signed numerator 数学桥试算及故障
对同一固定数学 y 及其倒序，用相同 exact OU 随机数、相同 Gaussian detector noise，通过 Matheron 条件 Gaussian rule 生成两条件桥。保留全隐藏模式、真实 finite g,H,u 漂移只作为 integrand。对 reference b0=−∇U0、实际 b=−∇U+β（真实 β divergence-free），精确 Girsanov log-action
    Z=−½[(U−U0)(X_T)−(U−U0)(X_0)]
      +½∫β∘dX −½∫div(b−b0)dt −¼∫(||b||²−||b0||²)dt.
前后势能端点严格直接计算，主动 circulation 与剩余势时间积分采用 nested exact reference paths 的 .004/.002/.001 trapezoid；尚无 Stratonovich 离散误差严格上包，不能以 reference path 的精确 Gaussian 性质代替积分精确性。用 ∆p(y)=Eρ[p0(y|x)E exp Z_f−p0(reverse y|x)E exp Z_r] 数学估计 signed numerator。只取两数学节点、每根旧静态四个固定中间记录、每个 x 16 reference 复本（8 antithetic pairs）。reference likelihood normalization 完全相同。

|节点|根|p/ref|q/ref|signed diff/ref|mathematical MC SE|initial record SE|weight ESS mean /16|
|---:|---:|---:|---:|---:|---:|---:|---:|
|0|0|0.99796|0.68324|0.31472|0.22453|0.25645|1.43|
|0|1|1.3759|1.556|-0.18011|0.20106|0.26881|3.04|
|1|0|0.65923|0.58868|0.070549|0.03677|0.049834|3.34|
|1|1|0.41292|0.4227|-0.0097802|0.018937|0.037482|3.28|

两根符号相反且不稳定，MC 方差和初态记录方差都远远大于希望辨识的 A 信息差。不能把如此 noisy 点当观测 KL。实际 conditioned Gaussian reference Jensen 下界仍是可靠数学结构，但 signed numerator 的普通重要性积分在此预算下 FAIL。

## 2. 精确离散 log-action conditional expectation 控制
对固定初值和数学 y 的 Gaussian reference bridge，条件一时均值 m_t 与方差 v_{p,t} 已知。U、U0 的端点 expectation 由 Eφ⁴=m_φ⁴+6Σv m_φ²+3(Σv)² 精确。E drift-defect² 用前轮三阶 Wick chaos 式。E b0·δb 用 Gaussian IBP 的 pair diagonal trace：E∂δb= m_ref−r−u E||φ||²/2（active trace=0）。对离散 circulation trapezoid，
    E [ (β(X_s)+β(X_t))·(X_t−X_s) /2 ]
       = (Eβ_s+Eβ_t)·(m_t−m_s)/2.
因为条件桥跨时 Fourier covariance 各实/虚 pair 等方差、对角，active pair diagonal trace 恰抵消。由此每个**离散 mesh** 的 E Z 精确计算，无需使用连续 Jensen 近似充当零均值控制。
用 Z−E Z 作为中心化数学控制：固定 Taylor coefficient exp(E Z) 和独立数学 replica folds 拟合线性 coefficient 两个版本。实际 R5 pilot 下 variance 仅轻微改善，部分 crossfit 更坏；不能通过把 log mean 当作真实 log likelihood 消除 heavy-tail exponential fluctuations。这是负结果，保留所有输出。

## 3. 参考 shell rate 的巨大改进，但仍不是 numerator 证书
原 full-H passive Hartree 中心 μ≈−2.09 和真实 active calibrated X0 平均相差很大，导致 reference RN drift energy 大。不同 reference 不改变真实路径。只在另一根旧无序静态快照上拟合 OU 每个 K shell 的线性 rate（真实一帧方差给 1/Var 与实际 drift regression 的等权 blend、正率下限），零模中心取该根平均；不利用 signed likelihood 或电影方向估计值。任意全 Fourier diagonal rates 的 Wick 公式仅把 linear chaos d=0 的系数单独保留，交叉 Gaussian IBP 按不同 pair rates，其他公式不变。
R5 两 held reference 零模中心 −.08733/−.26069，三相机低模 rate 约 (11.81,20.68,48.64)/(11.76,20.62,48.35)。同一旧静态初态、相同数学 pre=.04 和四节点：
- 原 reference E log L median ~−3.59，新参考逆 median −1.083/−1.068，energy median 1.099/1.075。
- 逆条件 Jensen lower 的旧静态边缘 / 原固定数学 reference density median 0.284、0.351（原 0.027/0.021，节点子集略不同）。
- 在同一数学 node0、同样 16 reference replicas 的直接 shell-OU RN pilot，mesh .001 的 mean log weight 约 −1.01/−1.49，对比旧 −3.38/−3.50，权重 ESS 平均约 6.94/3.99 of16（旧 1.43/3.04）；第一根 MC SE 降至 .100，第二根 .206，旧静态初态差异仍大且直接 signed 点不可靠。没有因此宣布正负或 A/B 关系。
下一步对旧完整批准静态根**全部记录**确定性积分 Gaussian reference p0(y|x)；再把中心化 correction p0(E L−1) 在随机旧记录上作数学子样本积分，避免用4个固定旧初态承担基准 likelihood 的全部误差。需独立定价有限旧样本、真实总体与 weighted RN 数学误差。

## 4. 严格全域 denominator anchor 覆盖定价（协作）
真实 full movie detector whitening 后，设 M 为单个 detector likelihood peak，q/M=E exp(−||y−Z||²/2)>0。后验 tilted latent law π_y 下，
    f(y)=−log(q/M)=½ E_π||y−Z||²+KL(π_y||prior) ≥ ½||E_π(y−Z)||² = ½||∇f||².
故 **sqrt(−2log(q/M)) 是 1-Lipschitz**（光滑正密度，零点按连续极限）。任意严格 anchor q(y_i)/M≥a_i，则
    q(y)/M≥exp[−½( sqrt(−2 log a_i)+||y−y_i|| )²].
A 真实共同空间平移不改变 q，可把距离换成同一 translation orbit 上的 inf；用有限角网格计算的最小距离是对真 inf 的上包而非下包，保守使用。此定理不依赖隐藏动力学、不是经验插值。
实际 R5 8 个现有 nominal anchor 与512个独立数学 OU points 复算（64×64 轨道角网格）：detector whiten 最近 anchor 距离中位 51.73，轨道最小上包中位 33.19；最佳 log denominator penalty 中位 −937（10%/90% 约 −1263/−682）。即使 anchor 自身严格，稀疏覆盖对30维核心完全不经济。不能为8个节点宣布全域界；必要的是逐条件 likelihood 计算与对真实分子控制，而非简单密集网格。

## 5. 可证明的实际 Girsanov 大权重 clipping 尾
在真实 P（不是数学 reference Q）下，log L=M_P+¼∫||δb||²，qv(M_P)=½∫||δb||²。以前一轮真实 Lyapunov W=exp(θR²) 与 LW≤−θW+θM0，停时 τ=first R>L 得
    P(sup_{s≤T} R_s>L)≤M0(1+θT)e^{-θL²}.
在未退出时，||δb||≤B(L)（实际 cubic、二次活动与参考线性 drift 的真实全 Fourier norm bounds）。指数 martingale 停时给
    P(log L>z, τ>T)≤exp[−(z−B²T/4)_+²/(B²T)].
与 exit 项合并，且每个 detector normalized M_y≤1，故**截去超大 RN 权重造成的整个真实电影未归一 likelihood 损失** ≤上述两项；对条件 bridge 损失再除 reference p0(y)。这给 clipping + bounded mathematical sampling 的严格路线。当前 R5 L=100 的退出上包对数 −144.45 充分小，但 global B约149247、T=.056，使 z≥3.12×10^8 才能获得 exp(−80) martingale tail，完全不具实用方差意义。需真正条件 local drift-energy 价格，而非对整个 R ball 的 sup；不宣称当前能严格校准已有 MC。
 
原物理 Gate D NOT PASS；真正 A 完整电影 signed numerator 和总体分母、原协议跨尺度指数仍待证。所有数学路径不计入物理实验次数，确认集继续封存。
