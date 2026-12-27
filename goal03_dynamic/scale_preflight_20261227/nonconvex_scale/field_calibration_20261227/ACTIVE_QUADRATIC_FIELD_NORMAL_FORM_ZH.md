# 真实三维主动场的二次坐标正规形：直接主动梯度项消去，UV 交换子与噪声度量保留

此前静态诊断与投影 Fisher 证明已把实际中间时间段定价，仍缺普通临界时间尺度的有符号抵消。本轮直接问：主动项 g P|∇φ|² 在长波变量上究竟是不是局部坐标依赖的“伪非梯度漂移”？得到真实有限 Galerkin 模型的精确代数分解，并用原已批准的六批 static snapshots 核验。**变换不能消除真实全场不可逆性；它把直接加性漂移旋度移到 UV commutator 与乘性噪声度量，可能帮助区分真实微观背景和临界信号。** 无新轨迹、无 R6、无时间箭头实验。

## 1. 有限截断精确生成元恒等式

物理 φ∈P（实 Fourier cutoff，K=−Δ），真实 Itô drift
\[
b(\phi)=-K\phi+R(\phi)+gF(\phi),\quad
R=-r\phi-\tfrac u6P\phi³+H e_0,\quad
F=P(\phi K\phi)-\tfrac12 KP\phi².
\]
D 为物理扩散，N 个实模态，实基平方和 N。定义数学 observable 
\[
\Psi=\phi+\tfrac g2 P\phi²,\quad J_\Psi=I+gM,\quad M=P M_\phi P .
\]
不假设全局单射。Itô 的二阶项是 gDN e0，故
\[
\boxed{L\Psi=-K\Psi+R(\phi)+gP[\phi R(\phi)]+g²P[\phi F(\phi)]+gDN e_0 .}
\]
在实际有限截断中完全精确：原 order-g 主动梯度项的 \(P(\phi K\phi)\) 与 Jacobian×线性漂移恰抵消。真实 diffusion tensor 为
\[
a_\Psi=D J_\Psi J_\Psi^T=D(I+gM)^2,
\]
不能把它替换成原常数 D I 而宣称等价物理。

工程坐标 X=√κ φ、g_eff=g/√κ、D_eff=1，公式同型 Ψ_eff=X+g_eff P X²/2；实际新 r,H 仍冻结。同一 snapshot 上 algebraic identity 核验 7200/7200 点，各尺度最大绝对误差 1.59e−14。

## 2. 加性漂移的首阶 rotation 精确仅剩 UV commutator

设 M₂=P M_{\phi²}P。原被动 Jacobian \(D b_0=-K-rI-uM₂/2\) 对称。主动 derivative 满足 \(DF-DF^T=-2[K,M]\)。在 Ψ 局部坐标（J 可逆的区间），\(D_\Psi B_\Psi=(D_\phi B_\Psi)J^{-1}\)，BΨ=LΨ，且
\(D_\phi B_\Psi=J Db+g M_b\)，M_b 对称。令 g 展开在0：
\[
\partial_g(D_\Psi B_\Psi-D_\Psi B_\Psi^T)|_0
= DF-DF^T+2[M,Db_0]
=\boxed{-u[M,M₂]}.
\]
若在固定 Ψ 而非固定 φ 处导数，还出现原 Hessian 沿坐标变动的导数，对称，故相同 skew identity。
\[
[M,M₂]=P M_{\phi²}(I-P)M_\phi P-PM_\phi(I-P)M_{\phi²}P .
\]
乘法在完整空间对易，因此**剩余的首阶加性 drift curl 纯粹为投影到 UV 截断外的交换子**。不截断的局部数学算例中此项为零。实际有限 UV 则不能丢掉它。对低 Fourier p,q，由 Cauchy 有
\[
|[M,M₂]_{pq}|\le
\|(I-P)M_\phi e_p\|_2\|(I-P)M_{\phi²}e_q\|_2+
\|(I-P)M_{\phi²}e_p\|_2\|(I-P)M_\phi e_q\|_2 .
\]
第一因子仅涉及因低 q 移位穿过边缘的一薄层高模，第二因子为复合物 cutoff leakage。跨尺度边界薄层矩需要严格估计。

**关键警告：** full-state 不可逆性不能由坐标变化消除。在 J 可逆局部，实际 stationary velocity \(V_\Psi=Jv\)，actual Itô diffusion \(a_\Psi=DJJ^T\)。变换密度 \(\rho_\Psi=\rho/|\det J|\) 给
\[
J^T a_\Psi^{-1} V_\Psi=v/D,
\quad
J^T a_\Psi^{-1}(B_\Psi-\operatorname{div}_\Psi a_\Psi)
=b/D-\nabla_\phi\log|\det J|.
\]
外微分的 pullback **保留原真实 thermodynamic curl**。首阶加性 drift skew 消去，真正不可逆 force 没有消失；乘性 diffusion/noise metric 正好需保留。原电影仍只观察 φ，不偷偷用 Ψ 代换物理装置。

## 3. 同一批真实 stationary-development 静态快照定量诊断

只读已批准6个 roots 的7200 unordered full-state snaps，未进行新的积分、未生成电影、未调参数。FFT 与测试脚本保留实际 frozen A/B 低6实方向，不择优。以下均为 fine h=.002 finite burn 点估计（链级 SE在 JSON），不是 continuum 证书。

### (a) 真实低观测的二次坐标差

Gaussian detector 对同一潜在 path 的两个不同 mean，数据处理给任何符号 ε的真实 n-frame 比较
\[
D_{\mathrm{KL}}(P^\phi_\epsilon\|P^\Psi_\epsilon)
\le \tfrac12 E\sum_j \|C_{wh}(\phi_j-\Psi_j)\|²
=n\,\delta_{cam}.
\]
这里只论 mathematically transformed observable，不真的观察 Ψ；每帧 \delta_cam= (g_eff²/4) Σ_{复模 p} E|(X²)_p|²/σ_eff,p²。stationarity 同一符号下逐帧均值相同。
 
|R|A δ_cam (per-frame KL upper plug-in)|B δ_cam|A 物理 UV 薄层平均 loss|B loss|
|---|---:|---:|---:|---:|
|3|.13252|.13201|.77295|.77038|
|4|.11642|.11722|.53155|.53112|
|5|.10097|.10402|.40758|.40772|

此 δ 的下降和 UV boundary loss 的下降值得进一步解析；但 R3→R5 的每帧变换差仍 O(.1) nat，远大于原固定盒 five-frame time KL~5e−5 nat。用 Pinsker+TV 三角将正反 movie 比较，误差≤sqrt(2nδ)，n=5 甚至接近/超过1，**该直接比较在现有有限盒完全不足以证明真实时序 KL/θ**。没有用该变换换掉原相机。

### (b) 全六维实际直接 curl vs transformed additive drift首阶 residual

以下为 \(||Db_L-Db_L^T||_F²\) 与 \(||-g u[M,M₂]_L||_F²\) 的实际静态均值，换回物理时间：

|R|A 原直接卷度|A 新首阶 residual|B 原直接卷度|B 新首阶 residual|
|---|---:|---:|---:|---:|
|3|.777612|.000677685|.831655|.000683247|
|4|.201061|.000262528|.243884|.000292199|
|5|.0639494|.000112225|.0759509|.000122404|

首阶加性漂移 curl 在这些有限尺度缩小数百至千倍，且从 R3 到 R5 原直接 curl 平方下降比首阶 residual 更快；**不能依据本有限比值认为变换带来的优势在渐近尺度持续增加**。真实 first-order skew identity 所有快照低 block 最大误差3.38e−15。这里没有估计 true thermodynamic-force curl 被降低，参见 exact mobility pullback。

对同一批数据固定每个 root/level/chain 首个存档快照（48状态×两相机，96 个矩阵）的真实 **有限 g** additive drift Jacobian，直接用 J^-1 e 的 contraction fixed point 实时求得：
 
|R|A direct sample mean|A finite-g transformed mean|B direct sample mean|B transformed mean|
|---|---:|---:|---:|---:|
|3|.507001|.000661471|.998371|.00131509|
|4|.202693|.000349020|.289578|.000400269|
|5|.0640823|.000104988|.0653800|.000159855|

表为每 scale fine 八个固定快照，不是额外实验或蒸馏样本选择。所有 inverse contraction \(|g_eff|\|X\|_\infty<.16\)，最大 inverse residual priced error <7e−14；没有声明整条真实平稳路径上 J 全局可逆。有限 g 验证显示首阶机制在这些点上没有被高阶完全破坏。

### (c) 实际低 diffusion block 尚有条件隐变量

J² 低 block 减 common scalar \(1+2g_eff X_0+g_eff²||X||²\) 后残差 Frobenius² fine A/B：
R3 .001576/.001607；R4 .001297/.001401；R5 .001005/.001076。不能仅凭它们接近标量，声称**条件 low drift/低扩散 Markov closure**；低与 hidden 噪声 cross block 仍存在。下一步应在 actual cut projection 中对变系数 diffusion term 保留 \(E[a_{LL}|x,Y]\)，使用弱生成元与相机 smooth tests 价格其 residual，明确 UV noncommutator 与真实低频 memory；不是把乘性噪声略去。

## 4. 附加 negative control：直接低静态 current witness 尚不能分辨

同一静态数据（no-arrow、post-hoc exploratory）也核对真实 \(E[v_\xi\cdot W]=E[b_\xi\cdot W+\sum_iD_i\partial_i W_i]\) 的低边缘 current 读出。取冻结 R3 信号 std per shell 作统一 normalization，A 的 \(F=\mathrm{Re}(z_1 z_2² z_3)\)，B 的 \(F=\mathrm{Re}(\bar z_1 z_2 z_3)\)，固定每 mode \(W_i=P_i\nabla F\)（分别 harmonic），其 sum \(W=\nabla F\) 在真平稳时应当 exact zero；以及三种径向 exchange \(W_i=r_j² ξ_i,W_j=-r_i² ξ_j\)。
 
实际细步长 phase-sum zero control normalized point/SE：
A R3 2.558/1.323，R4 −1.934/1.690，R5 2.795/1.353；
B R3 −.322/1.183，R4 −.822/.859，R5 −3.122/1.714。
这些 finite-root fluctuations 与真 gradient-zero 控制同量级；各个 phase/radial signed witness 的符号/大小跨尺度不稳定。保留全部矩与误差，不选单项宣称真实 current lower，更不能将它们代替原 KL。进一步精准静态 current 或条件 hidden covariance 需要新独立证据或解析界，不能直接重购本轮数据。

**判定：** quadratic 正规形给真正物理模型的 exact drift/UV/metric 分解，有限静态执行支持直接加性 curl 抵消。它没有解决非梯度 thermodynamic force 及 actual critical low-frequency hidden feedback；Gate D 继续 INCONCLUSIVE。没有任何追加模拟、R6 或确认集。所有输出是从前次已保存六个根的数据作静态再分析；完整代码与 JSON 可复算。
