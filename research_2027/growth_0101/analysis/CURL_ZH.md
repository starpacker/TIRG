# 不依赖预测量的整块方向信息下界

固定原三维 M1、零外场、物理驱动 $a=.18\sqrt3$，沿用[原短时 KL 增量](../../collective_0101/analysis/RAW_ZH.md)的 $V=R^3,\ D=V^{-1},\ v=b-D\partial\log\rho$。$B$ 同时删去零模和第一壳，$Y$ 是其余场。对两个深点乃至 $0\le\beta\le.234$，存在与盒子无关的 $c>0$ 使

$$
 \boxed{\qquad \Delta_B=V E\|v_Y-E[v_Y\mid Y]\|^2
                 \ge c a^2/R^2 .\qquad}                              \tag{1}
$$

同样适用于仅删任一第一壳共轭对。这里在**同一真实稳态**上直接下界 $\Delta_B$ 单项，允许 $P_B$ 任意大。机制是第一壳与大量剩余模之间的主动旋度。它在 $R\to\infty$ 时允许衰减，不能由 (1) 断言发散或给零模单删套用此界。

## 1. 终场二阶分部

取任意两个规范实 Fourier 方向 $u,i$，记 $\partial_u$ 为场坐标导数，$\nabla$ 为物理空间梯度。对于真实稳态密度有
$$
 E\left|\frac{\partial_u\partial_i\rho}{\rho}\right|^2\le C V^2 .      \tag{2}
$$
证明从真实不变律出发，运行单位时间。任取小的确定平移 $z=\theta u+\lambda i$。路径 $X_t+t z$ 在原路径律下的密度为
$$
 M_z=\exp\left(\int h_z(t,X_t)\cdot dW_t
               -\frac12\int\|h_z(t,X_t)\|^2dt\right),\qquad
 h_z(t,X)=\frac{z+b(X-tz)-b(X)}{\sqrt{2D}} .
$$
此处所有时间积分均在 $[0,1]$。可先停在路径出大球的时刻。停前的加漂移过程正是上述平移过程，出球概率随半径趋于无穷而趋零，故指数鞅质量为 1。每个有限盒有任意阶多项式矩。记 $\ell_z=\log M_z$，则
$$
 E[(1+M_z)|\ell_z|^3]=O_V((|\theta|+|\lambda|)^3).
$$
确实，在任一测度下对数都等于相应 Brownian 积分加上带正号或负号的半个能量。各系数用三次多项式差和原场或平移场的矩控制。由指数函数二阶余项至多 $C(1+e^\ell)|\ell|^3$，可在一范数中取混合二阶系数，不需要假设统一指数可积。

写 $h_i=(i-tDb(X_t)i)/\sqrt{2D}$，$h_u$ 同理，$N_i=\int h_i\cdot dW$。由 $E\psi(X_1+z)=E[M_z\psi(X_1)]$ 对光滑紧支测试取混合导数，得到
$$
 \frac{\partial_u\partial_i\rho}{\rho}(X_1)=
 E\left[N_u N_i-\int h_u\cdot h_i\,dt+
      \int\frac{t^2D^2b(X_t)[u,i]}{\sqrt{2D}}\cdot dW_t
          \ \middle|\ X_1\right].
$$
$D^2b$ 表示二阶导数。由于 $u,i$ 和物理梯度一致有界，原场四次势 $Q=\int X^4$ 有统一各阶矩，$\|Db(X)i\|\le C(1+\sqrt Q)$，$\|D^2b(X)[u,i]\|\le C(1+\|X\|)$。鞅四矩界给 $E|N_i|^4\le C V^2$，另两项的二矩分别至多 $C V^2,C V$。条件 Jensen 得 (2)。

## 2. 消去所有梯度和条件均值

取被删方向 $u$，剩余方向 $i,j$。写 $w_j=\langle j,v_Y-E[v_Y\mid Y]\rangle$。对两个剩余方向的旋度再沿被删方向求导。所有条件均值项都被消去，密度得分以及线性、三次势项也全消去。仅剩主动项，按分布有
$$
 \partial_u(\partial_i w_j-\partial_j w_i)
   =2a\int [j\nabla u\cdot\nabla i-i\nabla u\cdot\nabla j]=A_{ij}.
$$
不必对条件均值作任何正则性假设，它在全场空间局部可积，因为有限盒的 $\rho$ 光滑严格正且 $w$ 在稳态二次可积。用 $\rho$ 乘径向截断测试，放大截断半径。截断导数项由 $w$ 二矩及有限盒一阶 Fisher 界消失。于是
$$
 A_{ij}=E\left[w_j\frac{\partial_u\partial_i\rho}{\rho}
              -w_i\frac{\partial_u\partial_j\rho}{\rho}\right],
 \qquad E(w_i^2+w_j^2)\ge \frac{A_{ij}^2}{C V^2}.                    \tag{3}
$$

## 3. 同时累加正密度多组模式

在物理坐标上取 $u,i,j$ 为规范 $\sqrt2\cos$ 模，波矢分别 $p=e_1/R,\ k=n/R,\ k+p$，$n\in\mathbb Z^3$。限制
$$
 .4R\le n_1\le .5R,\quad n_1\text{ 为偶数},\qquad
 .1R\le n_2,n_3\le .2R .
$$
充分大盒时全部留在尖球内且属于剩余场，分组互不重复，有至少 $c V$ 组。直接作空间平均得
$$
 A_{ij}=-\sqrt2\,a(2p\cdot k+|p|^2),\qquad
 A_{ij}^2\ge 1.28 a^2/R^2.
$$
将 (3) 对这些正交组求和并乘 $V$ 即得 (1)。体积中的两次求导各付出 $\sqrt V$，实际可读的独立坐标数与 KL 的 $V$ 归一化恰好支付这两项平方代价。这里只用了坐标正交，并不要求独立。其他轴只需旋转坐标。

更一般地，若固定秩块含任一波数 $0<|p|\le.15$ 的共轭对，有 $\Delta_B\ge c a^2 |p|^2$。取 $k$ 在以 $.5p/|p|$ 为中心、半径 $.05$ 的球内，$k,k+p$ 都在剩余频带。格点数一致至少 $cV$，每个频标至多出现两次，且 $2p\cdot k\ge .9|p|$。故同一证明成立。这个推广给固定非零物理波数的常数下界。

[核验](check_curl.py)独立计算实模卷积、有限格点覆盖和归一化幂。仅用于检查代数以及组间不重复。
