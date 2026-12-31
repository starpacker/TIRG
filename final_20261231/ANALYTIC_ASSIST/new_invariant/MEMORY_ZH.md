# 真实初态信息、滤波记忆与易感度的守恒式

沿用[条件高初值微分](SMOOTHER_ZH.md)及[双边稳态创新](INNOVATION_ZH.md)。选择任意实 Fourier 低坐标组，允许只取零模，无隐藏稳定性假设。$Y=P_LX,\ Z=P_HX,\ h=P_Lb$，$\mathcal Y_t=\sigma(Y_s:s\le t)$，$\mathcal C_t=\sigma(X_0,Y_{[0,t]})$。以 $\widehat g=E[g(X_0)\mid\mathcal Y_0]$ 记稳态预测。定义
$$
 T_t g=\partial_H^0 E[g(X_t)\mid\mathcal C_t],\qquad
 m_g(t)=E\|T_t g\|_{\rm HS}^2 .
$$
对向量 $g$ 按坐标平方和。$T_t$ 保持低路径不动，并包含真实后验权的微分。

## 1. 记忆的一阶时间矩正是给出高初值的信息

有
$$
 \boxed{\quad
 2D\int_0^\infty m_h(t)\,dt=E\|h-\widehat h\|^2,\qquad
 \int_0^\infty t\,m_h(t)\,dt=
     2 I(Z_0;Y_{[0,\infty)}\mid\mathcal Y_0)\ \le C V .
 \quad}                                                               \tag{1}
$$
这里 $I$ 为以自然对数定义的条件互信息。特别地，即使未观察的模式包含全部非零软模，$T_t h$ 的二矩尾积分也至多为 $CV/t$。对秩正比于体积的低球，按秩平均所得记忆的一阶矩一致有界。

证明如下。令 $v_g(t)=E\|g(X_t)-E[g(X_t)\mid\mathcal C_t]\|^2$，$v_g^\star=E\|g-\widehat g\|^2$。给定 $X_0$ 后再加上时刻 0 前的低历史，不改变未来的条件预报。因此 $v_g(t)\le v_g^\star$。由[条件方差公式](SMOOTHER_ZH.md)式 (2)，
$$
 v_g(t)=2D\int_0^t m_g(s)\,ds .
$$
对初态的贡献，在有无额外给出 $Z_0$ 的两个低路径律下计算 Girsanov 熵差，得
$$
 I(Z_0;Y_{[0,T]}\mid\mathcal Y_0)
   =\frac{1}{4D}\int_0^T(v_h^\star-v_h(t))dt .                         \tag{2}
$$
具体地，额外给出 $Z_0$ 后的漂移为 $E[h_t\mid\mathcal C_t]$，否则为 $E[h_t\mid\mathcal Y_t]$，两个投影差的二矩即为括号。正密度、鞅表示与去停止同[真实滤波](FILTER_ZH.md)第 2 节，在起始时多给低过去即可。由 Markov 性，$Y_{[0,\infty)}$ 与更早低历史在给定 $X_0$ 后独立，故右边信息量不超过 $I(Z_0;Y_{[0,\infty)}\mid Y_0)$。在时刻 1 给出完整高端点，沿用[真实滤波](FILTER_ZH.md)第 4 节的全路径熵比较，有上界 $(E\|b\|^2+E\|Z_1\|^2)/(4D)\le C V$。漂移矩使用 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af)。所以 $v_h(t)\uparrow v_h^\star$，再由 Tonelli 交换三角积分得 (1)。

## 2. 不需要先假设滤波稳定

设 $f(X)=\langle e,Y\rangle-E\langle e,Y\rangle$ 是低线性观测，$g=P_u f$ 为全状态提前 $u\ge0$ 的预测。则
$$
 \boxed{\qquad E|g-\widehat g|^2=2D\int_0^\infty m_g(s)\,ds .\qquad}     \tag{3}
$$
证明需确认给出远过去完整初态最终无影响。由 Markov 性，两个预测差的二矩 $v_g^\star-v_g(t)$ 恰是给定 $\mathcal Y_t$ 后，再加 $Z_0$ 对 $f(X_{t+u})$ 的预测改进。因 $f$ 是观测量，条件互信息
$$
 I(Z_0;Y_{[t,t+u]}\mid\mathcal Y_t)
 =I(Z_0;Y_{[0,t+u]}\mid\mathcal Y_0)
   -I(Z_0;Y_{[0,t]}\mid\mathcal Y_0)\longrightarrow0
$$
由 (1) 成立。对 $f$ 先截在 $[-M,M]$，Pinsker 不等式给预测差二矩至多为此信息量乘 $2M^2$。截断误差由平稳性及投影收缩一致控制，故 $v_g(t)\uparrow v_g^\star$。条件方差公式对 $g$ 适用，由固定盒流微分和有限矩即可。该证明未使用交换无限过去和交叉条件期望的假设。

## 3. 易感度如何在原全驱动和可见创新间分配

令
$$
 G_t=\partial P_t f(X_0),\quad
 A_t=E[P_LG_t\mid\mathcal Y_0],\quad
 C_t=\frac{\operatorname{Cov}(h(X_0),P_t f(X_0)\mid\mathcal Y_0)}{2D},
 \qquad U_t=A_t+C_t .
$$
这里 $G_t$ 是全梯度，$U_t$ 是低创新系数。两者逐时不必相等。精确有
$$
 \boxed{\quad
 \int_0^t\!\left(E\|U_s\|^2-E\|G_s\|^2\right)ds
   =\frac{E|P_t f-\widehat{P_t f}|^2}{2D}
   =\int_0^\infty m_{P_t f}(r)\,dr\ge0 .
 \quad}                                                               \tag{4}
$$
因此在任何截止时长内，可见创新累积的能量都不小于原全驱动的累积能量。两边最终都有
$$
 \int_0^\infty E\|U_s\|^2ds=\int_0^\infty E\|G_s\|^2ds
 =\operatorname{Var}_\mu(f)/(2D)=\chi_e/2 .                            \tag{5}
$$

确实，对 $0\le s\le t$，$E[f(X_t)\mid\mathcal F_s]=P_{t-s} f(X_s)$ 的全驱动鞅系数是 $\sqrt{2D}\,\partial P_{t-s} f(X_s)$。同一个终态投影到 $\mathcal Y_s$ 后，创新系数为 $\sqrt{2D}$ 乘 $U_{t-s}$ 的时间平移版本。证明时与任意低可预测积分 $\int v\cdot dI$ 配对。$dI=dB+(h-\widehat h)ds/\sqrt{2D}$ 的第一项给 $A$，第二项由未来条件化给 $C$。低创新在初始低历史给定后有鞅表示性质，因任意有限时段上的条件转移律等价于起始低点出发的 Wiener 律。故两次鞅等距相减得 (4)，再用 (3)。最后固定盒半群二范数衰减给 (5)。

特别地，(4) 展开可得全时关系
$$
 \int_0^\infty E[2\langle A_t,C_t\rangle+\|C_t\|^2]dt
 =\int_0^\infty E[\|P_H G_t\|^2+\|P_L G_t-A_t\|^2]dt .
$$
用终止时间 $t$ 截断时左边还要多出 (4) 的非负项。直接丢掉协方差 $C_t$ 会把这些贡献全部漏掉。

## 4. 复频率和原静态响应时钟

对 $\Re z=\sigma>0$，$R_z f=\int_0^\infty e^{-zt}P_t f\,dt$，$U(z)=\int_0^\infty e^{-zt}U_tdt$。把终态换成 $\int_0^\infty e^{-zt} f(X_t)dt$，同一配对和随机 Fubini 给
$$
 E\|U(z)\|^2=E\|\partial R_z f\|^2
   +\frac{\sigma}{D}E|R_z f-\widehat{R_z f}|^2 .                        \tag{6}
$$
具体地，时刻 $s$ 的两种鞅系数是 $\sqrt{2D}e^{-zs}$ 乘相应复频率系数在 $s$ 的平移，初始预测相差 $R_z f-\widehat{R_z f}$。平方等距相减即得。由固定盒 Poincaré、能量等式和 (4)，$G_t,U_t$ 各自的时间二矩尾积分指数衰减。逐长度 1 的时间窗用 Cauchy，得二范数意义的时间绝对可积性。因此 (6) 在固定盒可取 $\sigma\downarrow0$。零模、零频时，
$$
 \chi T_q=E\|\partial(-\mathcal L)^{-1} f\|^2=E\|U(0)\|^2 .
$$
此处 $\mathcal L$ 为原时间齐次生成元。这将原有号时钟严格写成纯可见创新的能量，包含反馈的符号和时间次序。它没有给出 $U$ 的体积一致上界。尤其 (1) 控制的是隐藏初值的可预测记忆，而 (5) 还含低记录自身传播的效应。

## 5. 真实外场均值响应与有号抵消必须落在同一个圆盘内

只取单个零模，记 $K(z)=1-H(z)$，$H(z)$ 见[创新式 (4)](INNOVATION_ZH.md)，$A_\infty^{\rm hid}(z)$ 为[全未来隐藏导数](SMOOTHER_ZH.md)式 (1)。令
$$
 R_F(z)=E[\partial_q R_z f],\qquad \bar U(z)=E[U(z)] .
$$
则
$$
 \boxed{\ 
 |R_F(z)-K(z)\bar U(z)|^2
 \le \operatorname{Var}(U(z))\,
       [1-|K(z)|^2-E\|A_\infty^{\rm hid}(z)\|^2] .
 \ }                                                                  \tag{7}
$$
方括号一定非负。这里 $\operatorname{Var}$ 对复数取中心化模方。令 $N_B,N_I$ 为 $dB,dI$ 经 $\sqrt{2\sigma}\,e^{-zt}1_{t\ge0}$ 的积分，又令
$$
 S=\sqrt{\sigma/D}\left(\int_0^\infty e^{-zt}f(X_t)\,dt-\widehat{R_z f}\right),
 \quad N=E[N_B\mid X_0,\mathcal Y_\mathbb R].
$$
由 (6) 的鞅表示得 $E|S|^2=E|U(z)|^2$、$E[S\overline{N_I}]=\bar U(z)$，以及 $E[S\overline N]=E[S\overline{N_B}]=R_F(z)$。第三个等式使用完整初态和过去与未来驱动增量的独立性。由创新配对，$E[N_I\overline N]=K(z)$，给出 $X_0$ 后可删去低过去，故 $E|N|^2=1-E\|A_\infty^{\rm hid}(z)\|^2$。从 $S$ 和 $N$ 各自减去沿 $N_I$ 的正交投影再用 Cauchy 即得 (7)。这同时扣除了隐去的噪声能量及与真实创新的已知相关。静态极限中即使 $K$ 或隐藏能量仅取收敛子列，(7) 也对任一同一子列的极限值成立。
