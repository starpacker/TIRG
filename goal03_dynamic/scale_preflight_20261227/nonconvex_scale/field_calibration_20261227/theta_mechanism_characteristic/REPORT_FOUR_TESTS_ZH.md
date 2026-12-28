# 同一 A 五帧：联合消去 J²、JM、Jc 的四个有界 characteristic 测试
接续冻存两测试，不重新挑已有径向或第一跨模测试。原锚点同一三个复模、五帧、dimensionless h=1/4、Gaussian Q=π²/16、频率3/4。只新增同一跨模二比二的 3h、4h OU filtered tests（各自减去 F(u,v;nh)/F(u,v;h) 倍 h 时滞），并沿用已冻径向 mode (1,1) lag4。原两测试的有理 normalization 及逐项执行权重复核不变。特征函数数学定义、四阶 polarizations、局域时间齐次二阶生成元消去条件、实际支线区别见两测试报告。无相互作用数据读取或新采样。

## 严格 Gaussian 源响应矩阵
按列 [Jp,J²,JM,Jc]、按行 [radial,cross-filter2h,cross-filter3h,cross-filter4h]：
| |Jp|J²|JM|Jc|
|--|--:|--:|--:|--:|
|r|.005555117922592|−.007406823896789|−.002777558961296|0|
|c2|−.000255880518814|.000705981640995|.001188866798835|−.000642942749686|
|c3|−.000260813120698|.000714630737522|.001197985766225|−.000649402262026|
|c4|−.000161845790460|.000439661539389|.000732690765585|−.000398272061239|

全矩阵有向区间 determinant [-6.203292914942177e−19,-6.203292914942175e−19] 严格排零，Jp 不在这三个 nuisance 的 span 中。由 ||A^{-1}||₂≤||adj(A)||F/|det A| 得严格 σ_min≥1.502364008518043e−8；结合 Frobenius 上界，condition number ≤6.628711032539017e5（不是声称其实际等于该数）。任意四乘四 response-entry 统一绝对扰动 η <σ_min/4=3.7559100212951075e−9 保证仍为满秩。新增两个精确符号 (Rademacher polarization vs complex quartic) 检查通过。

第一列 cofactor 向量归一化（ℓ1=1，选择正目标符号），严格消后三列；冻存极精确有理近似权重约 [9.76666e−6,.241998078,−.436660513,.321331642]。实际冻结 coefficient interval:
- Jp: [1.2278754492678042e−8,1.2278754492678045e−8]
- J²: −6.291e−22 左右；JM: −1.329e−21；Jc: +6.931e−22。
逐电影 bounded test 通过每个 characteristic combo 的归一化和 ℓ1 权重。有限精度 exp 权重带来绝对期望误差 ≤4.149e−15（可用更高精度降低，不是物理噪声）。

**判断：** 四条有界读数在 Gaussian 源模型的总体数学上足以分离四个一阶方向乘积，但为此牺牲约20,344倍 Jp 信号幅度，相较两测试严重不良条件化。这是重要的可辨识性与有限预算的不同层次；不能拿满秩当作实际估计或 interacting 确认的实用成功。

## 实际尺度的误差价格
u=(J²,JM,Jc)，l 为冻存 ℓ1 权重。对每列 q 有 actual response perturbation δA_{iq}，令 e_q=Σ_i |l_i| |δA_{iq}|，则
 |E F_iso| ≥ |Jp|(v−e_p)−||u||₂ (||w_round||₂+||(e_J²,e_JM,e_Jc)||₂)−|other signed remainder|−e_impl。
源冻存 ||w_round||₂ 上界、v 及 e_impl 在 FOUR_LEAKAGE_BUDGET.json。若所有 entry error≤η，则每列 e_q≤η，三 nuisance 联合≤√3η。仅为例，当 ||u||₂/|Jp|=1 且其它费用为零时，必须 η< v/(1+√3)≈4.49e−9 才能保证这条固定 witness 仍非零；若多个 nuisance 规模更大，需求更苛刻。实用上，两测试保留较大主响应，但必须显式付款 JM/Jc；四测试可用于无噪 source 理论检验，而对实际 interacting 需建立近乎极限精度的 signed transfer。更好的选择需要 collaborator 输出四个完整五帧 connected response tensors（不限两组三点型四阶矩），再做 source-only Fisher/characteristic nuisance span 对偶，或者将可逆 static 信息作为单独同预算群体矩并付款。不能靠从 interacting 结果选出更好的频率来解决问题。

本证书严格只验证 Gaussian matching 方向矩阵、无界多项式转有界 characteristic 与四路 nuisance-null 的可行性。实际三维固定驱动、uniform RG 流和有限尺度误差均未证；不可宣称新指数已测量或 Gate D 通过。
