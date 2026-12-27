# 真实 MH 门的高壳条件 Gaussian 二阶投影：局部余量与真路径参考价格

继续原 R3、123 实模式、g=.02、h=.001、原零外场离散启动 48+16 步。目标是第三模条件中心化双桥的共享门贡献，不改真实 gate，不加入任何物理实验。上一轮共同 Gaussian 参考隐藏形状价格过松，本轮直接对**原非线性 MH 门**做高壳条件分解，而非把线性 OU 门直接当成物理门。

## 1. 原门与高壳条件二阶 Gaussian 投影

Q=1−Δ，G(y)=Qy+Πy³/6。真实被动 MH log gate L（主动 proposal 仍用同一个被动门）有精确式
```
L(x,y)=h/4(||G(x)||²−||G(y)||²)+∫(x+y)(y−x)³/24 .
∇_y L=(G(x)−G(y)+H_y(y−x)−h H_yG(y))/2,
∇²_y L=(D H_y[y−x]−h D H_y[G(y)]−h H_y²)/2.
```
H_y=Q+Π M_{y²}/2。DH_y[z]=Π M_{yz}。这些在实际 123 模 Fourier 核上独立作差分核对。

按源场 x 和 proposal 的其他坐标取条件，仅保留最高壳 Q=82 的 30 个实正交 Gaussian 方向。写 y=μ+ζ，其中 ζ 协方差为 2h I_high，空间点方差 v=2h×30=.06。μ 包含真实当前 proposal 高壳均值和已经条件化的其他坐标，而非替换整条物理轨迹。定义 L2 为 L(x,μ+ζ) 在该 conditional Gaussian 下的 Hermite 0、1、2 阶投影；R=L−L2。R 正交于所有二阶以下 Gaussian 多项式。L2 二次项物理矩阵为 E(∇²_y L)/2 在高壳的投影；其常数与仿射项可用同一有限 Wick 展开得到。

真实非线性二阶投影的负曲率可以定价。令
```
b=μ(μ−x)+v−h E[yG(y)],
E[yG(y)]=μ Qμ+82v+μ Π(μ³+3vμ)/6
       +(1/2)(Πkernel·Cζ)*(μ²+v).
```
通过 H_y²≥高壳上的 82²I（压缩二次型），E∇² L 在高壳 ≤−(h·82²/2)I+P_high M_b P_high/2。可用实际 Fourier Gershgorin 上界 bmax，κ=h·82²/2−bmax/2。若 κ>0，将 L2 写成标准白 Gaussian 的二次多项式时，各二次特征值绝对值≥hκ。即使其均值、常数和线性项任意，特征函数模长≤(1+4h²κ² t²)^(-30/4)，一维反演给密度上端
```
cκ = Γ(7)/(4hκ√π Γ(15/2)) .
```
纯二次参考 κ=3.362，严格数值 cκ<16.142361/nat。非线性情形 κ 取真实条件值，不允许用二次参考的常数硬套。对任意 ε,η>0，
```
P(|L|≤ε | x,μ) ≤ 2cκ(ε+η)+ E[R²|x,μ]/η²,
P(sign L ≠ sign L2 |x,μ) ≤ 2cκη+ E[R²|x,μ]/η².
```
这控制实际非线性 gate 的 kink 小球，不假定 gate 与第三噪声独立，也没有条件于「已接受」而遗漏归一常数；可直接用于非负、已接受事件的未归一价格。

## 2. 精确高壳 Wick 剩余阶数和系数

设 C_d(k) 是 d 个最高壳 Fourier 波矢的有序和计数，C_4(0)=3906，Σ_{k∈R3}C_3(k)=6378。原 L 的 ≥3 阶部分由以下组成：
- 局部三、四阶 Wick 核 coefficients
  c3=(4μ−2x)/24−h(Qμ+3·82μ)/12，
  c4=1/24−h·82/12；
- 非局部 −h||Π y³||²/144 的三至六阶 Wick 部分。

定义 A_0=Π(μ³+3vμ), A_1=3Π[(μ²+v)ζ], A_2=3Π[μ:ζ²:], A_3=Π:ζ³:。局部 d 阶的精确二范平方为 d!(2h)^d Σ C_d(k)|c_d,k|²。非局部的 (j,k,r) contraction 对应 d=j+k−2r≥3，其二范≤
```
r! binom(j,r)binom(k,r) sqrt(d!/(j!k!)) ||A_j||₂ ||A_k||₂ .
```
A_0·A_3 用实际 Fourier 系数的精确 Wick 计价；不同 d 正交。同一 d 内只作三角上包。该方法把 R 从原 gate 整个波动中分离；保留完整二阶 core，不将门本身 or gate margin 设为零。

真实 R3 deterministic conditional proposal fixtures（四种源场幅度）给残差 L2 上端 4.34e−5 至 6.58e−5，非线性 κ≥3.295，门符号变化的条件上端 2.38% 至 3.17%。这些 fixture 是实际 MH 核的浮点诊断，不是总体门符号比例。严格均方价格见下一节。

## 3. 原 protected 路径的真实有界平方余量

关键是不先对**所有** Gaussian 高阶 chaos 作四范再换测度。原 H(.55) 只以 θ(x)=min(1,sqrt(.55/(16h||f||²))) 剪主动力，保留实际 MH 门。当前 proposal 的高壳 Gaussian 创新在给定真实 H 源场及其他创新后仍完全独立。先精确在该高壳积分 R²，再对源场的条件标准差 σ_R 作外层 L4 价格即可：
```
E_H R²≤exp(.55) ||σ_R(x,μ)||^2_{L4(passive source+independent low Gaussian)} .
```
这是旧 H(.55) 前缀的 L² 价格；没有把接受事件后的候选当成无条件 Gaussian。被动 Gibbs 是 Q 白化 Gaussian 的中心对称凸倾斜，任意线性功能量的偶绝对矩不增（条件 Gaussian 边缘的倾斜由 Prékopa 保持偶 log-concave）。由 Fourier 投影 Cauchy、精确裸 Gaussian 模式和 Wick 壳计数，外层 μ 的点态 p 范用
```
σ_lin χ_p+h√123 [ (sqrt(ΣQ^-1)χ_{3p})³/6 + .02 (123−ΣQ^-1)χ_{2p}² ],
σ_lin²=Σ (1−hQ)^2/Q+2h(123−30).
```
χ_p 为标准一维 Gaussian Lp。对 c3 的线性 x、μ 项则按波数精确分权，不用整个点态最坏值。θ∈[0,1] 剪力逐路径受原 f 范上包。不同高阶 d 的 orthogonality 在条件期望内先用，避免了高阶 hypercontractivity 放大；A0×A3 保留实际 C3 最大计数。

全数值使用有理计数与 60 位区间运算。外层条件 σ_R 的 L4≤0.000651943936。比较核 H(.55) 下 E R²≤7.366860819e−7。原全路径 TV≤6.421563e−9 取自原保护 [b_time/PROOF.md](https://github.com/starpacker/TIRG/blob/750df7aff2188db2862f82d19abc29cffd65a97e/goal03r4_next/b_time/PROOF.md)；比较的 R 统一定义为 H(.55) 条件均值中心化的可计算函数，实际 p 路径只对已接受的 y 值计算。由 TV 转移有界 min(R²,c²) 乘接受指示，其他分支为 0。c=.01 时原 16 个后窗接受 edge 的截幅平方余量和≤1.178698759e−5，log-gate 平方单位，不是 KL nat。若不先积分高壳，旧式直接转移的上端约2.95672e−4，约松25倍。此处没有将未截的 R² 从 H 移交给真实 p。

另一个可直接证明的局部参考 KL 价：在真实转移 K_g 上只改 accepted 分支的共同 gate 绝对值部分，令
```
w(x,y)=clip((|L|−|L2|)/2,−c/2,c/2) on accepted; w=0 on reject.
K_ref(x,dy)=K_g(x,dy) exp(w)/E_{K_g(x,.)}exp(w).
```
K_ref 是人为数学比较核，包含源态归一化和拒绝原子，不是新物理实验。D(K_g||K_ref)≤e^c E[min(R²,c²)1_accept]/8，链式相加，取相同第48步真源分布。c=.01 时 16 步**真路径至该截幅参考路径**的 KL≤1.488182 μnat（H(.55) 原保护前提）。两向原电影方向 KL 不等于这一数，不能直接扣除。若要完全替换 gate 高阶项，还要付超帽尾，现有二矩给的 16 步并界仍过松（约.118），且源归一化、另一方向和 C 锚信息均未闭合。严禁将此报告为完整的第三模 KL 或 Gate D PASS。

复算：
```
OPENBLAS_NUM_THREADS=1 python -B mh_gate_conditional_chaos.py
python -B mh_gate_chaos_outer_price.py
```
下一步优先将精确二阶 gate core 与真实 A−B 双桥 signed pair 组合，利用 cap 高阶 residual 的小价格，而不是无条件替换原 gate。原离散严格 A/B 上界仍 1831.890469/4881.850156 μnat，确认封存，无新增采样。
