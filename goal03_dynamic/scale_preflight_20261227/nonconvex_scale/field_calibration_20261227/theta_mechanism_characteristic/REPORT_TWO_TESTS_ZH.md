# 同一五帧 Gaussian 锚点：有界 reversal-odd characteristic 双测试分离 Jp 与真正的 J²
原三复模 A 观测几何 (1,0),(1,1),(1,2)、五帧 0,h,2h,3h,4h；源代码给无量纲 Gaussian matching h=1/4, Q=π²/16，每复模标准化为 sqrt(w)X、总复噪声方差 .01。这里没有读取任何相互作用/主动 evaluation 数据，没有新增物理采样、改相机或帧数。特别地，h=.25 是理论校准时间，不自动等于 actual engineering h=.004；跨尺度匹配必须独立核对。另源 TIRG_Phase03_theta.zip 的 Library 版本 SHA 在 freeze JSON 内。

## 1. J² 不是此前 Fisher 局域竞争方向 X
原 movie.py 的响应 Y 和 X 分别是 Jp 与单一局域四场匹配项，不是完整 J²。我们从 mixing/audit.py 和 radial.py 读取真正三场本征坐标：a=−J, p,M,c；纯 J 线 p=M=c=0，物理 m_D=8J/3（加性坐标 U=−J,V=−J/3,readout β=2J/3）。因此单模径向三比一奇矩 W 的 Jp 系数 −2L_Q、J² 系数 8L_Q/3，二者比例固定 −4/3；相比之下跨模二比二 W_A^⊥(Jp coefficient −α,J² coefficient β) 的比例不同。二阶任意时间齐次局域生成元项在径向三比一为零，在二比二被原冻结 OU 滞时滤波消去；不涵盖任意记忆项。JM 与 Jc 方向独立，明确单列泄漏。

## 2. 有界特征测试，不把无界四阶矩直接转移到 interacting 数据
对四个实线性形式 ℓ_j(Y)，取固定 λ=3/4，
 C_l(Y)=1/16 Σ_{s∈{±1}⁴} (∏ s_j) exp(var_0(k_s·Y)/2) cos(k_s·Y),
 k_s·Y=λΣ_j s_j l_j(Y).
各项的 exp 只由冻结 Gaussian 协方差决定。Gaussian 方向密度二阶 leading 为四阶 Hermite 张量：A 的三点由半盒平移奇性严格为零，各可见模式二点时间差由空间反射与平移/平稳性消去；两次二次顶点/读出修正的连通树至多四腿（初阶三点可见张量零，故其断开六阶乘积亦零）。因此方向 characteristic response 是 Gaussian 因子乘 i⁴ T4:k^4/4!；Rademacher polarization 恰提取 λ⁴ T4(l1,l2,l3,l4)，不混入其它四阶矩。复乘积实部按偶数虚因子展开（含共轭符号），三个确切 SymPy 有理数恒等式测试全部通过。将整个模板减去五帧反序模板并按已知权重绝对和归一化，得到逐电影反序奇且严格 |F|≤1 的两个有限 cos 组合。归一化采用向上有理数；不依赖实际电影样本。所有频率、实/虚坐标及有理数近似系数保存在 FROZEN_TWO_TESTS.json。若用有限精度权重实现，整体期望误差绝对上界 4.96e−15，额外除 (1+该误差) 即可保持逐电影上界1。

径向候选仅在来源 Gaussian 数学锚点的三个模×四个滞时枚举12项，选择保证 |det| 下端最大（没有任何 interacting roots）。选择 A 模 (1,1)、第4个非零滞时即原最末帧。跨模为 Re U_t V_0（U=X_(1,0)X_(1,2),V=X_-(1,1)^2）的 2h−c·h，c=e^{−(w_a+w_b)h}+e^{−2w_c h}。反序在平稳下交换端点，不增加帧。最终分别24与128个 cos 项，但仅是对同一既有电影的两个固定标量读数；没有增加观测资源。

## 3. 严格 Gaussian 方向响应
|test|v (Jp)|w (J²)|
|--|--:|--:|
|radial|.00555511792259180|−.00740682389678907|
|cross|−.00025588051881399|.000705981640994708|

det=v1 w2−v2 w1 ∈[2.026549325436232e−6,2.026549325436233e−6]（60位有向区间，所有指数/归一化均计入）。精确 null 组合 w2F1−w1F2 再除 |w2|+|w1|；冻结有理近似权重和绝对值总和1。它保留 v_iso∈[.00024979636403189056,.00024979636403189067]，J² 残余约9.93e−18（是匹配阶权重舍入，不等于实际 interacting leakage）。这证明在冻结几何下 Gaussian 锚点的 Jp 与纯 J² 确有不同电影方向签名。不是只依赖 Fisher 范数的投影结论。

## 4. 真实 interacting 迁移的有符号付款（尚未验证）
设实际两条响应 v_i+δv_i,w_i+δw_i，|δv_i|≤e_vi, |δw_i|≤e_wi。determinant 价格为 |w2|e_v1+|v1|e_w2+e_v1 e_w2+|w1|e_v2+|v2|e_w1+e_v2 e_w1。若四项统一绝对误差 η，则充分条件 η 小于 LEAKAGE_BUDGET.json 给的约1.4e−4。真实 nuisance-projected test 的保守绝对下界是
 |Jp| (v_iso−e_v) − |J|² (|w_round|+e_w) − |JM| ⋅ .0008437058365 − |Jc| ⋅ .0005869934514 − 其他记忆/高阶响应的有符号价格 − 绝对实现误差，
其中 e_v,e_w 是冻结组合权重绝对加权的各方向误差。实现误差必须以绝对期望单位支付，不能把它误作 Taylor 系数误差。仅 JM 或 Jc 的单独允许幅度比 |M/p|<.2961 或 |c/p|<.4256（无其它漏项的理想情况），这两个 nuisance 相对主系数约3.38、2.35，不能因 faster irrelevant 就在目前三尺度删掉。其他 W_F 局域/非局域记忆、算符匹配、未观察尾部仍未界定。

截止此点严格取得的是同一 Gaussian matching anchor 上 bounded two-test determinant 和 exact local nuisance null。没有 interacting 响应误差证书，不声称实际上三维可转移、不声称 θ 指数或 Gate D。下一依赖：在实际 matched scaling 与真实不可逆生成元下分别评价两个固定 characteristic 读数的有符号 Jp/J² 响应及误差，或证明这样的连续性界；避免先用多个尺度标量比值拟合而重选测试。
