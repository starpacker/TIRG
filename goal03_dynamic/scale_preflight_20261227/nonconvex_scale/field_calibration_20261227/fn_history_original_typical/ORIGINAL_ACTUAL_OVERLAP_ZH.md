# 原 R3 真实稳态隐藏三角–A 四腿的严格有号重叠
范围：原零场 r=u=1, H=0, g=.02, R=3 (123 modes)，旧相机、五帧 h=.004；只用协作者原数学证书 (Library 原包 SHA256 87a179ae7c75b8acaeefe918adb9da9f1cb888d75972e33a55a0e66c04c1c14f)，不使用独立校准场/质量的任何数值，不新增物理采样、时序、确认。严格区间继承原上游数学、数值及概率事件，而非新增统计保证。

## 1. 实际隐藏三角的静态物理重叠（严格条件排零）
原 A a=(1,0,0), b=(1,1,0), c=(1,2,0)。旋转 B 三角，e=(0,1,0), e+b=c。Q=X_e X_b。A 原 c 坐标 covector 对应 W* = X_a barX_b²，故 M=E[W*Q]=E Re[X_a X_e barX_b |X_b|²]；反演立方对称保证 M 实。e 在 A 不可见。此为 actual stationary 静态量，不是人为开新读头。独立原 Gamma= N(.824e0,(K+2.974)^-1)，原密度 radius σ=.4251917227372341，即 ||dμ/dγ−1||₂≤σ。

原有序 Wick drift 差 D=B+Q_rate(X−.824 e0)，一次 q−K−r−u(m²+Σs)/2；二次 g(K_p+K_q−K_k)/2−um/2；三次 −u/6；常数只在零模 −rm−um³/6−umΣs/2+gΣK s。s_i=1/q_i。全部 123 个球内输入、所有收缩、零模保留。对 pentad T，普通乘积 = Wick 五阶 T5 + 2s_b Wick 三阶 T3。取 R=T5/λ5+2s_b T3/λ3，−L0R=T。真实 stationarity μLR=0 ⇒ μT=μ(D·∇R)。先合并立方轨道有符号系数，再用 exact rational Gaussian Var(ΠZ)=Σ_w α_w²∏n_k!∏s_k/|orb(w)|，均值是常数行；复实部由立方反演处理。|μZ−γZ|≤σ√Var，开根向上有理。原始无修正 T 仅±.000261402；第一次 Poisson [−4.424266e−5,+4.156598e−6]。选最大的五个 Wick 轨道对方差贡献，加入它们的真实 L 控制（每项真实 μL=0），按 Gaussian covariance minimize variance，浮点只提议权重，权重取有理后重新全部 exact 回算。本程序未以物理数据或符号选取试探。最终常数 −1.784427390649439e−5，variance1.4379027012269444e−9，严格条件区间向外显示：
**M∈[−3.3967411166609e−5,−1.721136646380e−6]**。

固定 B Hodge triad source 的高腿 κ=−166227/337175。复模式+共轭的 real physical inner product=2Re，故原 A 的实际重叠 2κM∈[1.6970379258e−6,3.3491812003e−5] 为正。原 A 完整 c 静态 real 配对 [6.20433260e−6,2.111944188e−5]，减去固定源重叠的 residual 仍∈[−2.7287479403e−5,+1.9422403955e−5]。不能把 B 条件速度 93.75% 的 R² 搬给 A（A 的 a 对旋转 B 隐藏），更不能以两下端相除宣称因果贡献率。

## 2. 真实 stationary 最优单隐三角投影，不是固定 B 系数
G=E|Q|²，P=E|W|²，通过同一 radius 和正交轨道范精确直接定价：
G∈[.00268872844858,.00527487228967]；P∈[.000176547422261,.000582830926003]；
p_proxy²=|M|²/(GP)∈[9.63554237e−7,.002430617237]，独立静态量，不从 IA 或 IB 倒推。
ℓ=E[v_c conj Q]=E[B_c conj Q]，因 Q 不含 ±c，score/divergence 项严格0。完整 B_c 多项式= D_c−q_c X_c，Wick 代价；直接区间 [−.043007469,.033578566]，同一数学控制方法（五个最大 residual 的真实生成元控制）精确回算得
ℓ∈[−.002838698012565,−.001069343201757]。
单通道 true L² projection J_Q=Q ℓ/G，M ℓ/G∈[3.4891570279e−7,3.5862015974e−5] (complex one direction)，real pair 乘2。这样证明 actual hidden quadratic current 与 A cubic covector 的非零同号重叠，无需固定 B 的 κ。完整 residual <W−Π_Q W,v−Π_Q v> 未排零；其他 p+q=c 通道可能带来抵消，故不能称主导。全 Gram 若要扩展：G_ij=E conj Q_i Q_j, ℓ_i=E conj Q_i v_c, M_i=E W*Q_i, verified positive definite G 时 J_quad=Q G^-1 ℓ，signed M G^-1ℓ，剩余双正交。仍需原帧距 actual dynamic propagation，不是 Jp/RG 证明，也未提高五帧 KL 下界。

## 3. 原 A 已有边均值的实际方差障碍（严格条件）
原四邻边的 μ_L=3.6690793368277629e−8，D_U=9.29053643966182e−7；固定 B_U=.000141382280 nat，要 log IA−2log IB>0 需 IA>B_U²=1.9988949098e−8 nat。若只用原 μ_L，需二矩 D≤1.3469585734e−7，下降6.8974倍。
原 source 正向 martingale m=E M_i²。其同刻主项 W=J_(2α)P+(J_(2β)−E*) H/q_c+E*CH，α=q_c、β=q_a+2q_b、E*=(exp(−2αh)−exp(−2βh))/(2(β−α))。用 exact rational lower coefficient W≤true W，48 signed permutation 的指数模矩精确得 γW=2.6478372278e−6，Var(ΠW)=6.8160858881e−12。原 density radius 得 μW≥1.5377622110e−6；减原绝对动态费用3.8940659384e−8 ⇒ m≥1.4988215516e−6。取 R_i=C_i+两 drift integrals，原 p=||C_i||₂≤.000051862704, x+y≤.000199040461。
对四段任意实权 w_j，Σw_j=1，M_sum=Σw_j M_j，||M_sum||²=mΣw_j²。Endpoint C_j 只与早段 M_i 相关，两个 drift 只与早段加当前 prefix 相关。Cauchy:
|〈M_sum,R_sum〉|≤√m [p Σ_j |w_j|√Σ_(i<j)w_i² + (x+y) Σ_j |w_j|√Σ_(i≤j)w_i²]。
除 ||M_sum|| 得 latent O 的 norm 下界；独立 centered camera noise 只增加二矩。均匀权给真正 E O²≥1.8691170827e−7；全部任意实权用 Σ|w_j|√prefix≤√3Σw²、当前≤2Σw²、Σw²≥1/4，得 true E O_w²≥1.3555427345e−7，仍高于所需 (1.00637×)。故仅使用现有 certified μ_L 与二矩 witness inequality，即使精确计算任意相邻重权二矩也不能达到该目标（高阶 series 修正 10^-8 级不改比较）。不是实际 IA 上界；μ 真值可能更大、新 witness 或非线性统计可改善。

独立 Gaussian comparator mathematical diagnostic：原 4 边方差6.9961421384e−7；加零均值 stationary endpoint difference 优化6.9724988269e−7，仅0.339%。All10 pair lags 即使假设未证明的 K(t) 均值比例，也只0.527%。更全面枚举固定五帧 Xa Xc barXb² 的375种时间赋值、186 odd reversal rows、106 个由平稳与内在倒序组成的未知均值组，拉格朗日最小 variance 并精确消掉未知均值组（数值解仅 diagnostic），最优6.9715468664e−7，仅0.353%。不把 Gaussian variance 当作真值。此结果支持优先新有号物理源，而非原边重权。

缺失：所有 quartic partition 之间 true covariance Gram、其他 μ_a,μ_b 和二+二分割真实 signed lag Duhamel。平稳 ΔP 可给代数关系，但三重 increments 的 signed expectation 尚无原保护；不能当零。当前新静态重叠结果并未改变既有原 .004 KL 区间或 Gate D。
