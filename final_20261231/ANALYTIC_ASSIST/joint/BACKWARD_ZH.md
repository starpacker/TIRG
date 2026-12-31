# 不要求任何额外矩界的真实条件时钟检验

沿用[重加权定理](TILT_ZH.md)记号。令 $d_R$ 为任意趋于无穷的正标度，
$$
 g=\|\partial\psi\|^2/d_R^2,\quad
 G=Eg=\chi T_q/d_R^2,\qquad
 \mathcal R_\delta=\delta(\delta-L)^{-1},\quad
 Z_\delta=\mathcal R_\delta^\dagger g,\quad
 B_\delta=(E\sqrt{Z_\delta})^2 .
$$
伴随相对于真实稳态。取任意 $\delta=\delta_R>0$ 满足
$$
 \delta\,[1+\log(1+G)]\to0.                                    \tag{1}
$$
**始终可以取 $\delta=V^{-2}$**。若 G 只按幂律增长，则还允许 $\delta=(1+\log V)^{-2}$。这里的时间选择只用于不等式，所求响应仍为原无折扣静态响应。

**定理。** 在 $B_\delta$ 有界的任意子列，
$$
 \boxed{\quad
 \frac{R_a R_F}{d_R^2}\ \ge\
 c\frac{R_F^2}{d_R^2}-\omega B_\delta-o(1),\qquad
 \frac{|R_F|}{d_R}\le\sqrt{B_\delta}\le \sqrt G .
 \quad}                                                       \tag{2}
$$
若 $d_R=|R_F|\to\infty,\ R_a/R_F\to0$，则每种允许的原时钟测法均要求
$$
 \liminf B_\delta\ \ge\ c/\omega .
$$
在 .234 和 .15625 分别严格超过 4.16 和 8.36。若 $\limsup B_\delta\le4,8$（分别），则 $\liminf R_a/R_F\ge .0105$。与整体积分时钟的差额精确为
$$
 G-B_\delta={\rm Var}(\sqrt{Z_\delta}).
$$
这里的上界前提只用于排除抵消，定理本身不要求 $G$ 有界、条件响应同号、慢分区存在或 $\|v\|$ 有高于一阶的一致矩。

## 1. 实际测量含义

在稳态两侧时间轴上
$$
 Z_\delta(X_0)=
 E\left[\left.\int_0^\infty\delta e^{-\delta t}g(X_{-t})\,dt\right|X_0\right] .
$$
不需要实现逆向模拟。对原可观测函数
$P(X)=\int_0^\infty E_X(q_t-Eq)dt=\psi(X)$，
在原正向时间计算二次变差，就有等价式
$$
 Z_\delta(X_0)=\frac V{2d_R^2}E\left[
   \left.\int_{-\infty}^0\delta e^{\delta t} d[P(X)]_t\right|X_0\right].
$$
$[P(X)]$ 指过程的二次变差增量，因 $d[P(X)]_t=2D\|\partial\psi(X_t)\|^2dt$。也可从每个正时间窗的**末态**条件化再增长窗长。给定完整末态比给定它的任何粗化给出更小或相等的 $B_\delta$，由条件 Jensen 得到。因此任何粗化给出的严格上界同样可用。此处 P 是理想完整状态预测，不能直接替换为两台冻结相机上的有限历史预测。

## 2. 显式可选的权

由[固定盒 Poincaré 界](POINCARE_ZH.md)，$G\le VP_*{\rm Var}(q)/d_R^2$，而原场二阶矩一致有界。故 $\log(1+G)=O(V)$，证明 (1) 的两种选取。

对任意固定 $\eta>0$ 取
$$
 W=\frac{\eta+\sqrt{Z_\delta}}{\eta+E\sqrt{Z_\delta}},\qquad
 \rho=\mathcal R_\delta W .
$$
在 $B_\delta$ 有界子列，W 有固定正下界，$EW^2\le 2(1+G/\eta^2)$，并且 $E W\log W\le\log E W^2$。故满足重加权定理的全部假设。由正向半群的 Jensen 和同一真实稳态下的伴随，
$$
 E[g/\rho]\le E[g\mathcal R_\delta (1/W)]
  =E[Z_\delta/W]\le B_\delta+\eta\sqrt{B_\delta}.
$$
代入该定理后，先沿子列取极限，再令 $\eta\downarrow0$ 即得 (2)。第二个不等式还可直接从 $\sqrt{\mathcal R_\delta^\dagger g}\ge\mathcal R_\delta^\dagger\sqrt g$ 得到。若 $\liminf B_\delta$ 有限可选取该有界子列，否则抵消的必要界自动成立。

若 $\delta_1<\delta_2$，则
$$
 \mathcal R_{\delta_1}^\dagger=
 \big[\delta_1/\delta_2\, I+(1-\delta_1/\delta_2)\mathcal R_{\delta_1}^\dagger\big]
 \mathcal R_{\delta_2}^\dagger .
$$
故 $B_{\delta_1}\ge B_{\delta_2}$。也就是说，在 (1) 允许的范围内，更短的历史可产生更紧的排除门槛。

## 3. 一个额外的可观测方向

令 $H\ge\epsilon>0$ 为末态的任意已知函数，可用 q、全场或一个固定粗分区，$EH<\infty$。无需求出条件分布，通过 Cauchy 有
$$
 B_\delta\le EH\int_0^\infty\delta e^{-\delta t}
                    E[g(X_0)/H(X_t)]dt .
$$
取 $H=\eta+\sqrt{E[Z_\delta\mid{\rm 粗分区}]}$ 再送 $\eta\downarrow0$ 即给该分区的最优值。脚本 [check_backward.py](check_backward.py) 只核验非可逆有限状态的伴随、频率顺序、Jensen 和定向估计，不提供大盒的原数值。此处尚未上包原过程的 $B_\delta$，没有新增积分或读取确认集。

