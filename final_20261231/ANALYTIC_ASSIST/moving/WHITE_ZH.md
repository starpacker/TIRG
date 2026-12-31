# 真实长波涨落的联合极限

本篇给[固定负质量窗](UNIFORM_ZH.md)的临界性作分布层面的判定。采用原场、真均值、零外场、固定物理驱动和原尖球，没有加入热浴或隐藏自由度。$R\to\infty,\ \beta_R\to\beta$。以下 $dy$ 为盒内平均，$\|\cdot\|$ 为其二范数，$V=R^3,\ D=V^{-1}$。

**结论。** 当参数沿[已证统一窗](UNIFORM_ZH.md)变化时，对任意**趋零**的波数上限 $\delta_R$，任取有限个实测试场 $\phi_{j,R}$ 满足
$$
 {\rm supp}\,\widehat{\phi}_{j,R}\subset\{|k|\le\delta_R\},\qquad
 \langle\phi_{i,R},\phi_{j,R}\rangle\longrightarrow Q_{ij}.
$$
在任意固定有限组时刻 $t_j$，真实平稳过程的向量
$$
 Y_{j,R}=\sqrt V\int\phi_{j,R}(y)(X_{t_j}(y)-E_\mu X_{t_j}(y))dy
$$
联合收敛到中心 Gaussian，协方差
$$
 \boxed{\,Q_{ij}\ c_\beta(|t_i-t_j|)\,},\qquad
 c_\beta(0)>0,\quad |c_\beta(t)|\le K_0 e^{-k_0 t}.                    \tag{1}
$$
所以等时极限是空间白噪声的涨落律，空间放大不产生额外的临界振幅。允许参与的模数随盒长发散，允许零模本身。时间协方差没有被假设为单指数。若时刻随盒变化，相互间时间差有有限极限或趋于无穷，则相同结论取相应极限并令 $c_\beta(\infty)=0$。这里不声称局部原场本身为 Gaussian。

另有一个范围不同的结论。**在整个 $0\le\beta_R\le.234$**，若从零初态出发且时刻固定，按实际时刻均值中心化后同样联合收敛到 Gaussian，协方差为 $Q_{ij} c_\beta^0(t_i,t_j)$。这是有限时结果，没有把它外推到深负质量的稳态。

## 1. 协方差的唯一极限

记 $\mu_s$ 为真稳态或零初态在时刻 $s$ 的分布。两种情况下均有
$$
 {\rm Var}_{\mu_s} F\le K D E_{\mu_s}\|\partial F\|^2,\qquad
 E_{\mu_s} |X(y)|^2 |F|^2\le K E_{\mu_s}(|F|^2+D\|\partial F\|^2).         \tag{2}
$$
第一种情况用[统一界](UNIFORM_ZH.md)，第二种用[转移的高斯 Lipschitz 界](LIMIT_ZH.md)，仅在有界时段上一致。第二式由对数 Sobolev、熵变分和点值次高斯尾得到，见[结构因子估计](../moving_static/IR_ZH.md)。下文常数在第二种情况可依赖固定时间上界。

以 $f_k(X)=\int e^{ik\cdot y}X(y)dy$，$C_R(k,s,t)=V\,{\rm Cov}(f_k(X_s),f_k(X_t))$，对其中一因子取复共轭。平移不变性给不同波数的正交性，空间反射给实值。(2) 给全频一致上界。平稳情况的 $|k|\le1/2$ 频率等度连续性由[结构因子证明](../moving_static/IR_ZH.md)给出。零初态情形的对应推导见下文第 2 节。

由[局部极限](LIMIT_ZH.md)，配合统一单点四矩，$E[(X_s(y)-EX_s(y))(X_t(0)-EX_t(0))]$ 有逐点唯一极限。它正是谱测度 $D\sum_k C_R(k,s,t)\delta_k$ 的 Fourier 变换（可用反射对称）。谱支撑紧、总变差有界，故测度弱收敛。等度连续性和格点 Riemann 和就给出 $|k|<1/2$ 上唯一连续极限密度。具体地，任取子列，将格点值作最近点常值延拓；模连续上界为 $K(|k-k'|+O(1/R))^\alpha$，故在内部紧集可再取一致收敛子列，每个子列极限都由弱极限唯一确定。

取该密度在零处的值定义 $c_\beta$ 或 $c_\beta^0$。由[结构因子上下界与弛豫](../moving_static/IR_ZH.md)，平稳时零滞后极限严格正，任意滞后有 (1) 的衰减。平稳时对时间差也等度连续，因为 $\operatorname{Var}_\mu(\mathcal Lf_k)\le KD$，由积分漂移与 Brownian 增量直接得到短时间归一均方增量为 $O(|t-s|+|t-s|^2)$。所以结论适用于随盒变化的时间差。最后在所有测试场的共同频带中，谱与零处极限的最大差趋零，乘系数后按 Cauchy 求和，得到目标协方差。

## 2. 随盒长增长的测试带和零初态的尖球边界

写 $F(X)=\langle\phi,X\rangle$，实 $\|\phi\|\le K$，$\phi$ 支持于 $m$ 个格点（含反射，$m\ge1$）。固定终时 $b$，$s\le b$，$b-s\le L$。令
$$
 u=\partial P_{b-s}F,\quad W=\partial^2 P_{b-s}F,\quad
 A=G^{1/2}W G^{1/2},\quad Z_s=D E_{\mu_s}\operatorname{tr}A^4,
 \quad G=I-.065K_{\rm sp},\quad K_{\rm sp}=-\Delta .
$$
下文 $K$ 表常数。共同度量的逐路径比较给 $\|u(X)\|\le K_L$，对每个状态都成立。声明
$$
 D E_{\mu_s}\operatorname{tr} W^4\le K_L m .                          \tag{3}
$$
给出相对[单模证明](../moving_static/IR_ZH.md)的完整改动。复指数单模的 $E_{\mu_s}|u(y)|^2$ 在空间恒定，来自初态和系数的平移对称性。实部或虚部的二阶矩由这个常数上包。多模逐点 Cauchy 后 $\sup_y E_{\mu_s}|u(y)|^2\le K_L m$，而积分至多 $K_L$。故
$\int(E_{\mu_s}|u(y)|^2)^2dy\le K_L m$。对 $u(y)^2$ 用 (2) 的 Poincaré 和 Young，照单模证明式 (4) 的再生核迹估计得
$$
 E_{\mu_s}\int |u(y)|^4dy \le K_L m + K Z_s .
$$
对任意保留空间有界 Fourier 乘子，或单次频移并投影之后的 $u$，同样成立。

沿实际路径，$A(X_s)$ 的漂移是 $-(J^TA+AJ+F_2)$，其中 $J=G^{-1/2}Db\,G^{1/2}$，此处 $Db$ 表漂移的导数，$F_2=G^{1/2}\langle u,\partial^2 b_{\rm drift}\rangle G^{1/2}$。鞅项系数为 $\sqrt{2D}\partial_i A$。故令 $B_s=D^2 E_{\mu_s}\sum_i\operatorname{tr}(A^2(\partial_i A)^2)$，有
$$
 -Z_s'\le 8\beta Z_s-4B_s+4D|E_{\mu_s}\operatorname{tr} A^3F_2|.
$$
这是沿时间倒向估计，未用 $\mu_s$ 不变。由[单模证明](../moving_static/IR_ZH.md)第 2 节对三次和主动项的迹 Cauchy，最后一项至多
$K_L (Z_s+B_s)^{1/2}[Z_s(m+Z_s)]^{1/4}\le 4B_s+K_L(m+Z_s)$。从 $Z_b=0$ 反向 Gronwall 即得 (3)，因 $G^{-1/2}$ 算子范数有界。

为补充第 1 节所需的零初态等度连续性，取单模，$0\le s\le b\le L$。对不含源频率及反射的宽 $r\ge R^{-1}$ 贴边壳，用 (2)、(3) 和迹 Cauchy 得壳内梯度二阶矩 $\le K_L r^{1/2}$。对两个内部源频率相差 $q$，$r=|q|\le1/8$，把一个梯度乘 $e^{iq\cdot y}$ 后投回球。令 $w$ 为与另一梯度之差。[原交换子式 (8)](../moving_static/IR_ZH.md) 是纯代数恒等式，沿 $X_s$ 对 $\|w\|_G^2$ 用 Itô 并从 $b$ 反向积分，二阶变差在上界中非正。直接交换项为 $O_L(r)$，移出球及返回球的两项在能量配对中由壳界和 (3) 后的四矩估计各为 $O_L(r^{1/4})$。故加回移出部分后，
$$
 E_{\mu_s}\|u_s^{k+q,b}-e^{iq\cdot y}u_s^{k,b}\|^2\le K_L r^{1/4}.
$$
从零初态时，两终时 $a,b$ 的归一化协方差由真实转移鞅给出，为 $2\int_0^{a\wedge b} E_{\mu_s}\langle u_s^{k,a},u_s^{k,b}\rangle ds$。同时平移两因子并用 Cauchy 即得 $K_L r^{1/8}$ 的模连续界。

## 3. 从协方差到整个联合分布

取任意固定实线性组合，可把系数并入 $\phi_{j,R}$。平稳时在最早观测前补足长度 $L$ 的平稳历史。每项只用末窗 $I_j=[t_j-L,t_j]$ 的转移鞅，余项为中心化的 $\sqrt V P_L F_j(X_{t_j-L})$。由 (1) 对应的统一 Poincaré 和标量弛豫，余项二范数至多 $K e^{-k L}$，各项可在不同的时刻截断。零初态时则取 $I_j=[0,t_j]$，无余项。鞅之和是单一实鞅的终值，
$$
 M=\sqrt2\int \sum_j {\bf1}_{I_j}(s) u_{j,s}(X_s)\cdot dW_s,\qquad
 [M]=2\int\Big\|\sum_j {\bf1}_{I_j}(s)u_{j,s}(X_s)\Big\|^2ds .
$$
固定 $L$，二次变差有逐路径一致上界，只与各段总长度有关，无需整个观测时域有界。对重叠段上的任意两个梯度用 (2) 得
$$
 \operatorname{Var}_{\mu_s}\langle u_{i,s},u_{j,s}\rangle
 \le K_L D E_{\mu_s}(\|W_{i,s}\|_{\rm op}^2+\|W_{j,s}\|_{\rm op}^2)
 \le K_L \sqrt{m/V}.
$$
末步由 (3) 与 $\|W\|_{\rm op}^4\le\operatorname{tr}W^4$。所有源的并集有 $m/V\le K(\delta_R+1/R)^3\to0$。记 $v_R=E(M^2)$，它等于二次变差的期望，故 $[M]-v_R$ 在二范数下趋零。连续鞅的有界二次变差给
$$
 E\exp(i\theta M+\theta^2[M]/2)=1,\qquad
 \big|E e^{i\theta M}-e^{-\theta^2 v_R/2}\big|\to0 .
$$
第二步把指数中的二次变差换为 $v_R$，误差由有界区间的 Lipschitz 界控制。平稳时 $v_R$ 与原线性组合的方差相差至多 $K e^{-k L}$，由余项二范数及原方差有界得到。固定 $L$ 先送盒长至无穷，再送 $L$ 至无穷，零初态情形则一步完成。第 1 节的协方差收敛和任意线性组合的特征函数给出 (1) 及联合极限。

更一般地，对任意聚集在趋零波数的有限组测试，只要每个固定正波数以外的测试二范数趋零，总二范数有界，且 Gram 矩阵收敛，就可按对角选择共同趋零的截断半径。丢掉部分的归一化方差由 (2) 趋零。因此也包括平均尺度逐渐放大的光滑空间观测。

## 4. 对判定的限制

白噪声涨落和统一时间衰减直接排除该固定窗内具有非平凡长波涨落尺度、临界慢化的移动临界点。它们允许尖球引起的微弱非解析频率修正，单看二阶差商仍须小心。深负质量点目前只得到零初态固定时段的极限。在真正的临界问题中，等待时间可以同盒长一起增长，不能用该有限时 Gaussian 性回答深负质量的稳态问题。
