# 夜间三关并行轮 02：严格验证两台相机的共同通道存在真实 bare-J² 竞争

**Gate D OPEN，未启动 Phase04。** 原 R3/R4 Fourier 截断与原物理探头；真实 interacting passive-base 的弱源解析系数，不是高斯动力学替代、固定驱动有限帧距结果、或临界统一系数。零新物理积分。本轮与轮01有限窗 Fisher 证据并行推进共同通道的关键竞争项；这解决了此前“完整 A 的 b,c_A 切片不能外推到 shared a,b”的严格证据缺口。

## Gate 3：真正 marginalize 第三模和全部隐藏模，原 shared a,b 二模纯 J² 不消失

先前 94163d6 的完整 A 的 b,c_A 非零结果没有积分掉第三模。此次直接在**原 shared V=span(cos a,sin a,cos b,sin b)** 做条件 Laplace/真实 Poisson 尾流，不把隐藏 c_A 视为已测量。a=(1,0,0)，b=(1,1,0)，c_A=(1,2,0)。保留原物理 K=9|k|²。先在 u=6、未归一化 cos 模式计算，有理结果最后乘12换成原 u=1、单位实 Fourier 模式（振幅和测试方向各 sqrt2、H^-1 与二阶 Q scale 为1/u）。

### 1. 正确的真实 hidden minimizer

沿观测 e(s)=cos b+s cos a，令 φ*(s) 是固定这两个观测实坐标时原 quartic U4 的唯一 hidden minimizer。由于 cos 反演对称、z 平移对称、场反号与 x 半平移组合，φ* 只含平面实 cos 且 x index 为奇数。R=3,4 的纯 b 三次谐波都不在 cutoff，故 φ*(0)=cos b。写
```
φ*=b+s k+s² l+o(s²).
```
真实隐态 Stationarity P_hidden G(φ*)=0、G=Pφ³，H0=3P b² 给 k_a=1,k_b=0、l_a=l_b=0；同一真实 odd-hidden 线性系统
```
H_hh k_h = −H_ha ,
H_hh l_h = −P_h(3 b k²).
```
计算得（模式写整数坐标）：
- R3: k=a−c_A/2，l=0。**原第三模确实被重新积分掉，极小点不是原 full A 的 e(s)**。
- R4: k=a−c_A/2−cos(3,2)/2；l=−5 cos(1,−1)/8+11 cos(1,3)/16+cos(3,1)/16。
全 hidden Taylor 0/1/2 阶严格复查；不把共用平面直接当 quartic minimizer。

### 2. 实际 weak projected tail 的正确公式

继 ACTUAL_PASSIVE_SCORE_DERIVATIVE_TAIL_CAMERA_ZH.md 的实际平稳 score C²、二阶 log-score C¹ amplitude limit：S homogeneous degree3，Q degree2；真实弱二阶投影电流在 A_amp→∞ 有局部一致
```
A_amp^-1 vbar^[2](A_amp e) -> F2(e)
 = D_h(β−∇S)_V H_hh^-1 S_h − Q_V(φ*) .
```
保留 Q_V 的 hidden-minimizer 图项；本轮不把它当作梯度。沿真实 odd φ*，S_h=d 仅非零于 even-x cos block（隐藏块全保留），H 对称性解耦；w=H_even^-1 d。需考察真实观测 b 分量 F2_b 的 s² 项。

这里可以**严格证明 Q_b 的 s² 系数为零**，无需伪造 Q 或删除图项。Q 是 degree2、在 true pure b ray 只可能梯度含 b 的整数倍；field inversion+half-x symmetry 又要求该梯度是 odd-x。R3/R4 只有 ±b 在 cutoff（3b 不在；2b、零模被 parity 排除），因此在 b ray 所有 hidden Q 梯度严格零。Q 在该紧 ray 邻域 C²：上一报告 deterministic quartic flow tangent J∼τ^-δ、J2∼τ^(1/2−2δ) 与 S C³；Q 的 degree4 integrand 二次导数尺度 ≤C τ^-1−2δ，整尾可积。由 Euler 齐次性
```
Q_b(φ*)=2Q(φ*)−s D_k Q(φ*)−s² D_l Q(φ*)+o(s²).
```
Taylor 的二阶 Hess 因两项精确抵消，剩余系数 D_l Q(b)=0。其一阶 s 项也因翻转 a 的空间平移消失；导数形式同样 o(s)，不需要 stochastic Q C³。

类似 d=S_h homogeneous degree2，沿 φ* 展开 d=d0+s d1+s² d2；d_l=D_l d(b)。Euler 齐次给
```
∂_b d(φ*)=2d0+s d1+s² d_l+o(s²).
```
所以真实 marginal 的 F2_b 二次系数
```
C2=[s²]<b,Dβ(φ*) w> − <2d0,w2> − <d1,w1> − <d_l,w0>.
```
真实 F2 仍 homogeneous degree1，空间平移 (x,y)→(x+π,y+π) flips a、preserves b；F2_b even、F2_a odd。若 C2≠0 则 restricted curl ∂_a F2_b−∂_b F2_a=2 C2 s+o(s)（cos 坐标度量为共同常数），严格非零，故真实 marginal weak current 不是零。不是拿 full camera 测得坐标近似隐藏图。

### 3. 独立精确有理 Sylvester 计算

对 even hidden d，原 quartic homogeneous Poisson transport
```
H d + Dd G = R_d=H β+(Dβ)^*G .
```
在 b ray G(b)=α b, α=3/4。记 H_E、H_H 分别 odd 与 even 真实 Hess block。令 D:D_odd→D_even，T(u,v)=D²d[u,v]。全保留的一阶、二阶 transport 考虑 hidden odd 沿线生成，不只对可见 a,b 求导：
```
(H_H+2α I)d0=R0,
(H_H+α I)D + D H_E = R'−H' d0,
H_H T(u,v)+T(H_E u,v)+T(u,H_E v)
=R''[u,v]−H''[u,v]d0−H'[u]D v−H'[v]D u−D G''[u,v].
```
第三式利用 D³d[b,u,v]=0；逻辑仅要求 d C²，能用 homogeneous 推导后作极限的差商（S C³已由 deterministic 流证明；在 b 附近沿 base radial 不需要假设完整 d C³）。代码一阶求全 odd basis，二阶在 H_E 封闭的 k 支撑子空间，三阶 transport source 和 Hess 变化由多项式精确中心有限差分（至四次，非近似差商）取得。然后
 d1=Dk，d2=Dl+T(k,k)/2，
 w0=H0^-1 d0，w1=H0^-1(d1−H1w0)，w2=H0^-1(d2−H1w1−H2w0)。
所有矩阵 BigInt 有理 Gauss 消元。附带原物理 adjoint 检查、纯梯度 source d 应与 source 自身完全一致的 0/1/2 阶检查、纯梯度 C2=0 检查。无拟合、无采样。

原标准化 u=1 的精确结果（系数 C2）：
| cutoff | pure J² | bare mixed Jλ（两排列之和） | pure λ² | total original β² |
|---|---:|---:|---:|---:|
| R3 | -34139394/1519 | +20002626/1519 | 0 | -14136768/1519 |
| R4 | -69554077596/3822025 | +39989704860/3822025 | 0 | -29564372736/3822025 |

V_J=−2P(φKφ)，Vλ=−β−V_J；原 β=−V_J−Vλ，结果为二次型，混合系数 total−pure J²−pure λ²。两个真实 shared-sector bare J² 系数都严格非零（负号），真实 physical total 也非零，混合反向抵消但不全部抵消。**这排除了“共同 a,b 没有第三模，所以 bare J² 在它自身 marginal 中按对称性完全消失”的机制。** 上轮的指数排斥判据有了真实有限盒竞争源，而非仅 full-A 切片的推断。R5 起纯 b 的 3b 在截断内，不能沿用本计算的 pure-ray Sylvester；严禁据此宣称跨 R 渐近界或已排除 Jp 主导。严格跨尺度仍取决于 renormalized coefficient、幅度与实际时间。

复算：`node exact_shared_tail.js`，输出 `shared_tail_exact.json`。

## Gate 2：共同二模真正有弱时反方向，Gaussian detector 不自动抹去

对 original shared stationary marginal，上节证明真实二阶弱电流非零，故存在共享坐标紧支撑光滑测试 f,g 使
```
∂_h|_{h=0} (E[f(Y_0)g(Y_h)]−E[g(Y_0)f(Y_h)])^[2]
= 2 E_passive[f ∇g · vbar^[2]] !=0
```
（选择局部梯度测试再以 f 局域化；stationary current identity、反交换。电流定义的归一化与原扩散保持一致）。真实有限 R weak source differentiability 与连续 h 导数按已有 passive Poisson 及有限时传播条件使用。故对每个 R=3,4，**在一定充分小正 lag**，shared 二帧的 weak second-order antisymmetric signed law 非零；在 small nonzero source 且已知 Taylor remainder 达成的范围，actual shared noisy law 不可逆：独立 Gaussian 卷积对有限签名 measure / tempered distribution 注入，不能消灭非零的该系数。五帧 A/B 都包含 shared 二帧观测，数据处理继承这条弱短 lag 下界的严格正性。此结果加强了“共同模式也可能承担真实信息”的物理判断。明确不证明原 frozen .004 lag 非零系数、不控制固定 a=.02 的高阶 remainder，更不证明 A/B 跨尺度排序。原 R3 固定主动稳态有条件 IA<IB 不变。

## Gate 1：有限最优 Fisher 一致下降量转移到真实正质量慢临界切片

轮01的 uniform finite-T saving 可在此前正则慢切片下成立，而不是只对全平稳平均。设固定非负有界 Lipschitz f，E f(Z0)≥p0>0，Z=q normalized critical scale，S→0, VS→∞，任意固定物理 t，E|Z_t−Z_0|²→0。沿实际模型的原 full score s_q(X_T)，adapted Malliavin IBP gives s_q=−E[S_path|X_T]；加终点权重 f(Z_T) 用 Jensen，因真实控制 u 的全局 Lp（有界空间 G, DG, KG 加原 Q 和 G all fixed global moments），S_path/√V uniformly L4，故 f(Z_T)−f(Z_0) 的 L²→0 可在 score upper 中直接替换。Itô 等距在初始权重下有效，不引入未知倾斜分数。真实有限时间慢切片再使确定性 theta baseline cost = Λ_f+k_f coth(k_fT)+o(1)，k_f²=E_f||Db e0||²，Λ_f≥.098（此前严格 trace 下界），k_f 紧。

线性局域 L_z=2a M_z(KX) 在每个切片也有一致非零 E_f|L_z|：原移位 phi_R 仅改变 q 的 constant coeff O(1/V)，因此标准化 Z 的 shift O(1/(V√S))→0，f Lipschitz。设 f≥p0/2 的原事件概率≥c。其上原状态或移位态至少一个 |L_z|≥l/2 且 f≥p0/4，有限移位 KL 转移给原真实联合 event probability≥c_f>0，无需 f 严格正、无虚假 weighted-KL support inclusion。故在真实切片 E_f|L_z|≥l_f>0。原 E|L_s−L_0|≤C(s+√s) 用 bounded f 转移，同轮01两起点 conditional J_i subtraction 证至少一段切片平均可预测量≥c_f。

选择每一脉冲在其真实起点已知 G_i，weighted cross-term 在该起点的 f(Z_ti) 条件下是 −E_f|J_i|；在统一初始权重 f(Z0) 下的替换误差 o(1) 由 slow label 与实际全局 Q all-order、bounded pulse 的 cross term L² 界。B_i weighted 上界统一。因此
```
E_f s_q²/V <= [Λ_f + k_f coth(k_f T)]/2 − c_{f,T} + o(1), c_{f,T}>0
```
是每个正质量慢临界切片的实际 finite-optimal-ramp Fisher 上界一致严格改进。未证明 c_{f,T} 大于 finite T gap、未得无限时间成本统一改进，不修改 .0307025683 力方差门槛，更未给总体真实反馈上界或真正 ξ。

三关继续开放，保留上述真实数值负/正证据。