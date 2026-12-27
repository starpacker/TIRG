# 同一真实驻态的 forward/reverse 插值：camera-only Fisher 的隐藏控制消元

此前 initial-state direction Fisher 路线 87200dc 与 actual auxiliary arm transfer 260eb952 保留了隐藏切向。这里推进到**直接对真实相机 movie 的时间方向插值 Fisher**，即无需假设 arm 近似 Markov、也无需先求 `c-s` 的每个矩阵元素。它给 actual hidden feedback cancellation 一个真实控制优化形式。没有重新开始物理实验。

## 1. 真实 direction parameter 的 conditional score

固定实际同一个 physical drive 的真实不变 ρ，L_a=−H+aA，a∈[-1,1]，b_a=D∇logρ+a v，初态 X_0∼ρ 与 a 份额无关；a=±1 对应真实 forward/reverse，而非 ±物理 g。假定共同保守 Markov realization 与局部化可证（此前真实 stationary form）。输出 Y_j=C_wh X_(t_j)+G_j。

令 ζ_t=∂_a X_t 在同一初态及 Brownian 下的变分，ζ_0=0，dζ=(Db_a ζ+v)dt。任选适应于隐藏 Brownian（不依赖 detector G）的有限能量控制 u_t，构造
  h_0=0,quad dh_t=(Db_a(X_t)h_t+v(X_t)+sqrt(2D)u_t)dt.
则 Brownian 方向 Malliavin derivative D_u X=h−ζ（变分方程同上），对固定 arbitrary smooth camera movie W
  ∂_a E_a W
    = E_a[D_G W[(Cwh h_j)_j]−D_W W[u]]
    = E_a[W(Σ_j (Cwh h_j)·G_j−∫_0^T u_t·dW_t)].
真实 movie 的 direction-interpolation score 精确为上面括号在 Y_a 条件下的期望。用 Gaussian 独立与 Itô isometry、conditional contraction：
  **I_cam(a)≤inf_{adapted h,u} E_a[∫||u||²dt+Σ_j||Cwh h_tj||²].**
这里 I_cam(a)=E_a |∂_a log p_a(Y)|²。局部化、二阶积分矩/共同 stationary semigroup 条件需保留；绝不假设 forward/back martingale 独立。控制是数学法证明用的 drift compensation，不实际施加改动。

## 2. 实际隐藏方向的 feedback cancellation

选择 Cwh h=0 的隐藏坐标 subspace P_H，P_L=I−P_H。令
  dh_H=P_H Db_a h_H dt+P_H v dt, h_H(0)=0,
  sqrt(2D) u=−P_L(Db_a h_H+v)。
这条 h_H 始终处于 hidden directions，Gaussian 观测代价为0，故得真实方向 Fisher 的明确上包
  I_cam(a) ≤ (1/(2D)) E_a ∫ ||P_L v+P_L Db_a h_H||² dt.
括号是**实际低 current 与隐藏传播 feedback 的有符号和**，不是全场 current 能量或两个绝对值。真实主动高带演化仍有 P_H Db_a P_H，低场源仍用固定物理 v。其 cancellation 正是 prior Schur/conditional regression 希望证明的机制，不过在实际 stochastic tangent 中表示。

也可允许 h_L 有限以在低 drift compensation 与真实帧时刻 Gaussian readout cost 之间优化；源路径依赖不能用离线未来 Riccati 控制偷换为适应型。简单 u=−v/sqrt(2D),h=0 退化为全路径 Girsanov Fisher，代价大；最优隐反馈如果成立可能显著削弱它。

## 3. 从实际方向 Fisher 到检测必要时间

平方根 camera density 沿真实 a 插值的路径长度：
  Hellinger(P_+,P_−) := ||sqrt(p_+)−sqrt(p_−)||₂
    ≤ .5 ∫_{−1}^1 sqrt(I_cam(a)) da.
相应 triangular/J_mov ≤ Hellinger²，Bayes 20% 判错需 J_mov≥(1−2δ)²。若上述 adapted feedback cost 能证明在实际固定驱动、匹配 camera 上 ≤ C n b^-κ（或其他严格长记录预算），则可直接推出必要帧数正幂，而不先要求 full KL 的无界 log tail。这也是一个可以结合真实 Fisher 观测信息与 signed operator 推导的充分条件。

目前**没有证明** actual hidden h_H 高带稳定、括号的定向相消或其 time/scale 代价。v 是真实 current（需真实 stationary score 或 Hodge），并非只把已知 active polynomial gF 代入即可。各 a 的 Db_a、v 均为真实同一 stationary protocol；不能使用被动 OU Jacobian 冒充 actual. 原用户零场与新共轭场分支不得混合。未做新模拟，Gate D/θ>0 未通过。
