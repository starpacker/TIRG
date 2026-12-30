# ROUND 61 — 真实中心共享观测下的条件相位荷：弱额外腿的精确相位资源与纯功率竞争

2026-12-31 07:29–07:33 Shanghai。Gate D OPEN。原 R3 连续稳态、零场、g=.02、h=.004、原相机噪声；ROUND53 已支付实际 A 四腿与 B 三腿 nonzero 证明。此次只研究数学读出后处理，不改变物理采样、原 detector、验收口径或物理协议。零新积分、未动确认集。区别于 ROUND54 同时弱化完整电影，本轮共享两个模的原 detector 灵敏度**保持1**。

## 1. 实际中心共享 observation 的全荷分解

取足以继承 R53 真见证的子观测：中心帧 S=(noisy a,b)，额外腿 latent c 在前后 h 的两帧 L=(L_+,L_−)（实/虚标准化），额外读出 Z+εL，ε→0。P/Q 正反时方向的 S 边缘严格相同：共同稳态中心帧。实际 shared a,b 为整格平面上的 unimodular 生成元，所以 S law 在独立 U(1)^2 相位转动下严格不变；读出噪声圆对称保持此事实。

记 a,b,c 的相位荷：A c=2b−a（符号 convention 改变不影响平方），B c=a+b（第三腿取负时同理）。对于真实条件 latent distribution，旋转 S 的两相位 φ_a,φ_b 等价于同时旋转两个 c 的相位 n_a φ_a+n_b φ_b：
n_A=(−1,2)，n_B=(1,1)。这同时来自真实动态平移等变、实际稳态和圆 Gaussian detector；并非假设 extra 独立或假设 Gaussian 物理场。

将 p_ε(z|S)−q_ε(z|S) 按额外四维 standard-Gaussian Hermite 阶分解并按 common c 相位荷 r∈Z 分解。第 d 阶允许 r=−d,−d+2,…,d。荷间在 L²(P_S×γ) 正交，不同 Hermite 阶也正交。条件反向差的首阶系数是实际 conditional mean difference D(S); R53 证明 D 不恒零，中心共享实际 η=1 下 K=½ E||D||²>0（两个前后额外腿方向相反，R53 写成 E||D_+||²）。这不是完整五帧 KL 的同一系数。

现对中心 S_a,S_b、以及两额外帧共用的 c 相位进行独立 wrapped-Gaussian jitter，方差 v_a,v_b,v_c。S law 独立相位不变 ⇒ 旋转后 S 与所施 jitter 随机角仍独立。固定 S' 的条件 latent mean/cov 可对原条件分布按对应相位 character 作 Haar/heat 核平均。额外圆噪声旋转分布相同，所以此后处理与 Gaussian 读出交换。于是每个 charge-r 条件 Hermite 系数被**精确**乘上
exp[−r²(n_a²v_a+n_b²v_b+v_c)/2]。
这是对条件似然差全部阶的线性系数关系，归一化共享边缘不变。参考 R54 的总电影 phase decomposition 只能同时 weak；这里 η=1，实际 shared 非线性后验完整保留。

## 2. 正的实际弱额外 KL 系数对相位资源的精确指数

首阶 w=±1。故 R53 actual positive coefficient 在 jitter 后为

K_A(v)=K_A(0) exp(−v_a−4v_b−v_c),
K_B(v)=K_B(0) exp(−v_a−v_b−v_c).

因此 b-only jitter 的**相对系数衰减严格为 exp(−3v_b)**，与系统动力学不变、共享 detector 灵敏度从未弱化相容。若原中心条件 K_A,K_B 有限且正（已证），任意足够大的 b-only jitter 在数学弱 extra 极限中使 A<B，即使未知未经 jitter 的中心子观测 coeff ratio。不能因此断言原完整五帧或 ε=1 的相位损失、临界指数或实际 Jp 主导。Jitter 只是数学后处理，未采取为物理新相机。

条件展开的严格性：有限 R3 true latent 指数矩由 R51 的真实密度比较及 Gaussian 模矩界支持。Gaussian mixture likelihood p_ε(z|S) 的 Hermite 级数在 L^p(P_S×γ) 的足够小 ε 圆盘内解析（条件 Jensen+真实指数量；可任意固定 p 先缩小圆盘）。其逆密度由 Jensen
p_ε^{-1}≤exp(−ε z·E[L|S]+ε² E||L||²|S/2),
q 同理；用 z Gaussian 及真实指数矩，其所有所需固定 L^p 在小 ε 均匀有界，趋1。因而用 KL 的二次插值公式、Hölder 和解析余项，KL =½(1+o(1)) ||p_ε−q_ε||²；度数判别、charge 平均、条件化均支付。Huge finite noise/ε 不是物理 t 或 z。

## 3. 当中心相位完全丢失：第一个可见的严格纯功率系数

令 b 或共享两相位完全 Haar 随机化。因为每个相机 n_b≠0，此会对 latent 两额外腿施加共同 c 相位 Haar 平均，从而 charge r≠0 的全部条件 Hermite 系数消失；一阶全零。共享 S 的剩余相位（a 或任意二者）对剩余 r=0 的 conditional moments 不提供新信息：平移群为 U(1)^2，r=0 条件函数本来仅依赖两个共享模的功率。

此时记 S_pow=(|S_a|²,|S_b|²)，δP(S_pow)=E[||L_+||²−||L_−||² | S_pow]。真实物理反演把每个 Fourier 模共轭且保持 S_pow，因此 conditional cross-frame E L_+ ̅L_− 为 real；在反转下交换两腿，cross second moments 不产生差。共同旋转又使非共轭二阶及每腿各向异性矩消失。二阶 Hermite 反向差只含两个单腿功率基 U_±=|z_±|²−2，范平方均4，互相正交。其系数的矩差分别 δP,−δP，故 conditional KL 为
**I_center,phase-erased(ε)= ε^4 E[δP(S_pow)²]/4 + o(ε^4).**
可为零。该严格结果不是用单一静态曲率项代替真实 signed finite-gap 功率。若实际 δP≠0，才说明去相位后还残留额外四次方向信息；如 δP=0 更高阶。R54 已定位全五帧的异模功率 J_{ij}(h) 对比；此处是具体中心-power 后验条件版本，能够从固定一对 shared power statistics 给下界，但原实际 finite-gap 纯功率差并未完成定号。R53 非零 triad/quartet 不能推断 δP 非零。

## 4. 由观测造成的“指数交叉”警告

若数学 b-only jitter v_b=s log(1/ε)，s>0，已证非零一阶相位贡献的 KL 抛物系数对应 ε^{2+4s} (A) 与 ε^{2+s} (B)。二阶 r=0 的功率项仍 ε^4（若实际 δP 非零）。从所有阶的 Hermite charge parity，d≥2 非零偶荷至少 |r|=2，d≥3 非零奇荷至少1，余项严格更高；因此若 δP_A,δP_B 都非零，两个中心子观测在该**观测**极限的 exponent 分别 min(2+4s,4)、min(2+s,4)。例如 .5<s<2 时 A 可呈 power-dominant 而 B phase-dominant，完全不需改变物理动力学。因此仅用不同观测指数或 phase sensitive sector 不能区分物理 J²/Jp；必须独立证明固定真实相机条件下算符重整化及动力学传播。δP 是否非零仍实际未判，故这只是精确条件交叉律。

Gate1：R56–60 原真实 R4/R5 static/clock/response/risk 诊断不支持干净临界增长，但尚未严格排除固定驱动零场临界。Gate2：真实 R3 固定五帧条件 IA<IB 保留；相位读出解析式不改变原检测或扩展原临界族证明。Gate3：物理 z、两个正 θ、actual J²/Jp 和 singular EPR 均 OPEN。零新增物理积分、确认封存、无 Phase04。
