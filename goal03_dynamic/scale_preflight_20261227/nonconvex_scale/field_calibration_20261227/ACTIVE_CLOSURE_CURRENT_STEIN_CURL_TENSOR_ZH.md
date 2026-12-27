# 原相机最低阶时间箭头的真实 current tensor：静态 Fisher–curl 精确反解

继 A/B 三模 sign-interaction 分解 d3019953、真实左右 Fisher stress 及线性 block 相同结论。本次把 **B 三阶闭合、A 四阶闭合的可观察局部时间反向响应**组织成一个实际 single-frame posterior current tensor，精确由真实相机边缘 curl 与非 Gaussian Stein score 的加权配对决定。没有把 conditional direct physical curl 偷换成整个边缘 current，也没有使用 Gaussian latent law。

## 1. 真实相机边缘 current 与静态 Fisher discrepancy

令 Y=C_wh X+G 是真实平稳单帧白化 Gaussian 传感器，m=6 个实 Fourier quadrature，p_Y 为真实边缘。其均值零（非零空间电荷），协方差 S=diag(s_i)（平移不变性、同实共轭对等噪声；s_i=1+signal variance，有限尺度 SNR 已另行匹配）。真实边缘 current
  j(y)=E[C_wh v(X)|Y=y],  div(p_Y j)=0.
不是把 Y 过程假定 Markov；仅为瞬时边缘加权不可压缩性。

定义相对同 covariance Gaussian 的 Stein score discrepancy
  e_i(y)=∂_i log p_Y(y)+y_i/s_i.
积分分部给 E[Y_i ∂_i log p_Y]=-1，故
  E e_i²=I_Y,ii−1/s_i ≥0.
这是真实 output Fisher 与 Gaussian same covariance 的差，不能凭匹配 SNR 当作已趋零。对固定 charge，Gaussian readout 保证静态 p_Y smooth，相关积分需用实际矩支付。

## 2. 闭合 current 三阶张量的精确反演

对三实坐标 i,j,k（不同，或下述 lower signed moment 项为零时可重复），定义
  A_i=E[Y_j Y_k j_i(Y)], A_j=E[Y_i Y_k j_j(Y)], A_k=E[Y_i Y_j j_k(Y)].
div(p_Y j)=0 用 test Y_iY_jY_k 得 A_i+A_j+A_k=0。
定义真实相机边缘 curl K_ij=∂_i j_j−∂_j j_i（含隐藏条件 covariance，不是仅 E[dv|Y]）。
实际 stationary integration by parts（E j=0）：
  E[Y_k K_ij]
     = A_j/s_i − A_i/s_j − E[Y_k(j_j e_i−j_i e_j)]
（若 k=i 或 j，Kronecker 边界项亦为 E j=0）。
记 x_i=s_i A_i，D_ij=s_i s_j(E[Y_k K_ij]+E[Y_k(j_j e_i−j_i e_j)])，则
  x_j−x_i=D_ij, Σ_i x_i/s_i=0.
由此有精确反演
  A_i = − [Σ_(j≠i) D_ij/s_j] / [s_i Σ_l 1/s_l].
该式保留三阶中性源的**相消条件**，不把每个不同源的绝对矩加总。可定价的充分界：
  |D_ij|/(s_i s_j)
  ≤ sqrt(s_k E|K_ij|²)
   +sqrt(E[Y_k² j_j²] (I_Y,ii−1/s_i))
   +sqrt(E[Y_k² j_i²] (I_Y,jj−1/s_j)).
它把实际隐藏 conditional leakage、非 Gaussian 静态 Fisher deviation 和实际 current-weighted moments 都显式保留。**不能用 direct curl 的选择性替换这里的整个 K_ij**。这里的 Fisher deviation 可独立于时间箭头在同一静态相机测量或严格分析中定价。

同样，若某 n 元闭合 monomial 的所有低两阶 signed current moments 为零，设 A_i=E[j_i∏_(l≠i)Y_l]，div current 给 Σ_i A_i=0（重复指标按 multiplicity）；用 R=∏_(l≠i,j)Y_l 乘边缘 curl 分部，额外 ∂R 项正是低两阶 current moments，故消去后
  E[R K_ij]+E[R(j_j e_i−j_i e_j)] = A_j/s_i−A_i/s_j.
以同一加权 difference-system 反解。实际所有线性 signed covariance E[Y_i j_j] 由平移和反射精确零：同不同角色之间不耦合，同共轭对 antisymmetric circulation 在反射下奇。这允许用于 A 的最低四次闭合（即使一个模重复）。若以后 n>4 时低阶 signed moments 不为零，必须另行保留这些导数项。

## 3. 对真正两帧 time-arrow witness 的局部导数

对线性信号 f_i(X)=(Cwh X)_i，Gaussian emission 的 probabilists' Hermite H_r(Y_i) 满足 E[H_r(f_i+G_i)|X]=f_i^r。故用对应 Hermite-corrected 产品 P_rest(Y) 表示 n−1 个 latent 线性因子。独立两帧噪声下，
  D_i(h)=E[P_rest(Y_0)Y_{h,i}−P_rest(Y_h)Y_{0,i}]
        = ⟨∏_(l≠i) f_l,(P_h−P_h†)f_i⟩_ρ.
在实际 generator 定义域，
  D_i'(0)=2 E[(∏_(l≠i) f_l) A f_i]
          =2 E[Hermite_rest(Y) j_i(Y)].
若所有其余 quadrature 不重复，Hermite_rest 就是原始乘积；重复时校正项为更低阶 current moments，若上节已严格零则同样等于 A_i。这实际是**真实物理 current 的局部时间不对称源**，不是弱驱动 Girsanov 的系数，也不要求低 SNR。

因此 B 最低三阶闭合 D_i'(0) 取决于一个具体的边缘 curl–Stein current tensor；A 的三阶按真实整数 charge/reflection 全部严格零，四阶才有许可的局部源。这个等式可用作另一 agent 实际时间谱/中性不同源项的低阶 source audit，也解释为何「线性相机 strain 相同」并不将闭合响应固定相同。

## 4. 严格限制

局部 D_i'(0) 的上界或非零不是冻结帧距 h~τ 上的 D_i(h) 结论；需要实际时间传播、相位 aliasing 与更高 order 源；之前 rotating Gaussian negative control 已说明这一点。Gaussian output 的静态 Fisher discrepancy 不自动消失，真实中性 hidden covariance 仍通过 K_ij/score-current 配对进入。这里没有新增样本或提供现成数值，亦不声称 B 或 A 的完整 KL 指数已经被证明。固定驱动 Gate D 仍未通过。
