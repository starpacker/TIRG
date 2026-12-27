# 临界尺度的主动-only 谐和 Schur 延拓：不用总受力、无小回馈假设

承接 827cc8f 的单模零边缘流与 centered-memory 因子分解。在真实多模 cut，直接 \(PAP\) 已不必为零；用总受力 B 的 small-feedback 条件又可能被协作方实际隐藏受力谱底破坏。这一轮采用**真实可逆 Dirichlet 对低投影的谐和延拓**，先精确吸收任意大的对称记忆，再写真实正反 Schur 差。规范化后只剩不可逆生成元 A 的直接提升与有符号隐藏回馈。没有要求 active coupling perturbatively small，亦没有用原始 B/D 衰减。另用同一批已完成的静态快照构造真实数学 test 的有限 Galerkin form，核对临界时间频率上的实际数值口径，**不是全算符 upper**。

## 1. 实际低投影上的 reversible harmonic extension

真实 stationary \(L_\pm=-H\pm A\)，H 非负自伴，A skew。λ>0 为物理或等价工程真实 Laplace rate，\(G=\lambda+H\)。P 是实际相机低变量 algebra 投影（可先取真实 test 的有限维子空间）；Q=1−P。令
\[
G_P=PGP,\quad G_Q=QGQ,\quad
S_0=G_P-G_{PQ}G_Q^{-1}G_{QP},\quad
L_0=\binom{I}{-G_Q^{-1}G_{QP}}.
\]
\(L_0 f\) 在所有 \(Ph=f\) 中最小化实际 reversible energy \( \langle h,Gh\rangle\)，即
\[
P L_0 f=f,\quad Q G L_0 f=0,\quad L_0^*G L_0=S_0\succeq\lambda I.
\]
这定义了真实低 projection 约束下的谐和延拓。不是用 passive Gibbs 替代实际 active density；H 仍由真 ρ 的 Dirichlet form 决定。未改实际观察。对 unbounded form，先在共同核心的实际 test 子空间使用有限 Galerkin 块，再按闭 coercive form 的可达极限延拓；没有断言任意不保持 form domain 的投影可以无条件使用 operator product。

令 \(C_0=[L_0,Q]\)，则 \(C_0^* G C_0=\operatorname{diag}(S_0,G_Q)\)。主动块：
\[
A_{00}=L_0^* A L_0,\quad A_{H0}=Q A L_0,\quad A_{0H}=-A_{H0}^*,\quad A_{HH}=QAQ .
\]
在此真实 reversible orthogonal graph chart，**所有对称高低交叉块精确消失**。实际 full resolvent 的 low compression 仍由 Schur inverse 给出，因为坐标变换保持 low component、\(C_0^*P=P\)。直接计算：
\[
\boxed{S_\pm=S_0\mp A_{00}+A_{H0}^*(G_Q\mp A_{HH})^{-1}A_{H0}.}
\]
过去总漂移 B 的巨大对称/隐藏涨落只进入 reversible lift 和 S0，不再出现在 active block numerator。若 A=0，即使 raw centered drift B 具有 hidden-floor，A00 与 AH0 都严格为零、正反差为零。这与前次协作方 hidden.md 的可逆受力底一致。

## 2. 无小回馈条件的真实 signed 临界响应

设
\[
U=S_0^{-1/2} A_{00} S_0^{-1/2},\quad
C=G_Q^{-1/2}A_{H0}S_0^{-1/2},\quad
B_Q=G_Q^{-1/2}A_{HH}G_Q^{-1/2},\quad
T=(I-B_Q)^{-1}.
\]
U、B_Q skew。实际 \(T_s=(T+T^*)/2=(I-B_Q²)^{-1}\succeq0\)；\(T_a=(T-T^*)/2=B_Q(I-B_Q²)^{-1}\)。正向、反向的 S0-normalized Schur operators 恰为
\[
\widehat S_\pm=I\mp U+C^*T_\pm C,
\quad T_+=T,\ T_-=T^* .
\]
故真实 symmetric memory 与 signed skew 分开：
\[
\boxed{W=I+C^*T_s C\succeq I,\qquad
K=U-C^*T_a C,\qquad
\widehat S_\pm=W\mp K.}
\]
此处不能丢掉任何大 reversible memory；也不能仅以 C 的全态 norm 或 raw B 强弱判断方向性。令 \(Z=W^{-1/2}K W^{-1/2}\) skew，
\[
\boxed{W^{1/2}(\widehat S_+^{-1}-\widehat S_-^{-1})W^{1/2}
=2Z(I-Z²)^{-1},\qquad
\|2Z(I-Z²)^{-1}\|\le\min(1,2\|Z\|).}
\]
没有 \(c<\sqrt2-1\) 或微扰收敛要求。这同样证明 Dreamer 提出的实际 high-corrector 正定耗散建议；与直接低投影相比 S0 是 true reversible Schur baseline。因为 S0≽λI、W≽I，实际 λ-normalized low resolvent signed response 可以由上述真实 Z 定价，而不是用不含 memory 的低 generator 代替。

最关键的是 K 的**符号差**。对任何真实 low graph directions f,g，
\[
\langle f,K g\rangle
=\langle \ell_f,A\ell_g\rangle-\langle Cf,B_Q(I-B_Q²)^{-1} Cg\rangle,\quad
\ell_f=L_0 S_0^{-1/2}f .
\]
后者可写成 actual skew-generator 的 signed spectral pairing
\[
\int \frac{i\omega}{1+\omega²}\,d\mu_{Cf,Cg}(\omega),\quad
\mu_{Cf,Cg}=\langle Cf,E_{-iB_Q}(d\omega) Cg\rangle.
\]
这 ω 是归一化 hidden skew operator 的谱，不是物理时间频率，也不是 H 的本征频段。核在小值和远大值处均小，\(|\omega|\sim1\) 最难。保留 direct 与 memory 的真实 signed difference，不能把两项绝对值相加后称为抵消，也不能把大 B_Q 直接当成大方向信息。

实际单模 \(PAP=0\) 不意味着 \(A_{00}=0\)：reversible lift 包含真正的隐藏场。若 P 只含单一 complex mode cos/sin 的线性不可约表示，空间平移与反演 commute 强制二维 skew U 与有效 K 都为零；多个有相同 charge 的 nonlinear copies 则允许不同源间 skew。真实相机 B 的 q1 有 \(X_{q1}\) 及 \(X_{q2}X_{q3}\)，A 的相应 partner 为 \(\bar X_{q2}^2\bar X_{q3}\)（degree4 闭合）。这个选择适用于真实 reversible extension 与整个 hidden memory 图，不是仅直接低漂移；静态 phase closure 差不自动成为 θ。

## 3. 真实探索性有限 Galerkin：同静态快照、高频复合源，不是新 acquisition

为了看 active-only 正规形的代数量级，复用此前 6/6 approved root 的 unordered full-state snapshots。没有动力学积分、没有多时矩或读取 R6。固定 charge q1=(1,0,0)，真实 camera P 取两个函数（linear x1、各自 closure partner），Q 候选为物理 |k| 最大值落在 [0,3)、[3,6)、[6,9] 的三个对称平方/gradient-square 与全 cubic source。候选来自真正的 active generator（不可增加物理公式）。对于 Fourier polynomial f 用 exact analytic ∇f 和 L_+ f（包括 cubic 的 \(6N X_p\) diffusion term），真实静态矩估计
\[
C_{ij}=E\bar f_i f_j,\quad H_{ij}=E\nabla\bar f_i\cdot\nabla f_j,\quad
A_{ij}=\tfrac12 E(\bar f_i L_+ f_j-\overline{L_+ f_i}f_j).
\]
工程 D=1。由 spatial reflection 对 complex form 取 real 等价于真实 symmetry averaging。P 两方向先 Gram 正交，Q 扣 P 后固定相对 \(10^{-10}\) eigenvalue threshold 去精确退化（秩 R3/4/5=5/6/7）；真正 \(G=\lambda_{\rm eff}I+H\)。λ_eff 固定网格1,3,10,30,100，包含实际临界工程时率约 10；输出全部矩阵、8 chain jackknife、两个 paired levels。没有依据这些结果调选 basis 或频率。

fine、λ_eff=10 的有限算符 nominal 值：

|R/cam|旧 raw-centered transfer norm|active C norm|U_01|memory skew correction_01|F_eff,01=U−correction|λ·compressed skew_01|
|---|---:|---:|---:|---:|---:|---:|
|3 A|.07337|.03082|+.027328|+.000000814|+.027327|+.011473|
|3 B|.08055|.03187|−.003917|+.000005690|−.003923|−.001859|
|4 A|.07790|.07582|−.022950|+.000065643|−.023016|−.010378|
|4 B|.08053|.07630|−.011829|+.000054773|−.011884|−.006046|
|5 A|.05659|.05884|+.031135|+.000004798|+.031130|+.013236|
|5 B|.05628|.05839|−.034485|+.000034899|−.034520|−.016825|

这些是真实有限样本小 basis 的数值，并没有显示所需 decay。尤其真实 stationarity form 缺陷 \(\|L+L^*+2H\|\) 在 whitened form basis 中约 17–40，active A norm 约2.5–8.4，数值误差远高于微弱 memory correction，B/A U 的独立链 SE约 .009–.020，A 的 sign 随尺度反转。**保留这一负结果：现有静态样本不能可靠量出临界 signed skew，有限 Galerkin 数据不能作为全算符上界或任何 KL/θ 证书。** 只是诊断实际 numerator/false condition 的量级。原 physical snapshots 没有时间顺序，不用它们作 time spectrum。

所有 Galerkin graph algebra identity 与直接 finite matrix compression 的差≤~10^-16；实际 empirical generator stationarity defect 独立显示，不用 symmetry projection 或强制梯度修复掩盖它。

## 4. 确定性通用代数复核与下步

另200 个正 H/skew A 矩阵的 active-only reversible harmonic congruence：Schur error5.33e−15, skew1.78e−15, computed feedback PSD minimum −4.44e−16（浮点），纯 reversible case raw Hqp/centered B 可大（entry3.97），active graph 精确零。Dreamer 关于不需小总回馈阈值的建议由本真低投影 reversible lifting 证明落实。

定位后的关键对象是临界 λΔ=O(1) 的真实 **K=U−C^*T_a C** 在 actual camera 读出的相关方向，尤其隐藏复合零总动量的带符号谱。需要实际 \ell_f 的 active transport 与条件 covariance 控制（或在新增被明确授权的独立证据中严格估计）。当前有限静态 Galerkin 的弱数值不能补足原离散 MH 的联合误差或真实跨尺度 θ。未启动新物理轨迹、未启用 R6/确认集；Gate D INCONCLUSIVE。
