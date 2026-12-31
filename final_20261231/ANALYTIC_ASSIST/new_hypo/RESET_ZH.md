# 同一梯度幅度的全部场点都可免费替换

[横向控制](STEERING_ZH.md)沿梯度幅度的水平面连续运动。本篇允许从某条水平面的一块瞬时转到另一块，甚至无需连通性。每个时段仍使用原方程的真实转移。逐段可选全局**最不利**的代表场点。转移中所有符号在取平方之前保留，所付代价能分为真实切向的缩短、方向与振幅的联合热方差、末端场的选择熵。

## 1. 原转移上的精确恒等式

采用[原 M1 记号](SIGNED_PATH_ZH.md)。$G=I-.12K,\ M=G^{-1}$，$v_\tau(x)=G\partial P_\tau f(x)$，$r_\tau=\|v_\tau\|_M$，$r_0=\|e\|_G$。用剩余时间 $\tau$ 记
$$
 d_\tau(x)=\beta\tau+\log r_0-\log r_\tau(x)\ge0,\quad
 d_\tau(x)=+\infty\ \text{若 }r_\tau(x)=0 .
$$
固定 $0<h\le\tau$，从任一 $r_\tau(x)>0$ 的场点按**原律**走 $h$，终态为 $Y$，切向矩阵为 $\mathcal J$，记
$$
 z=e^{-\beta h}G\mathcal J^\top M v_{\tau-h}(Y),\quad
 L_x=E_x r_{\tau-h}^2(Y),\qquad
 K_x(dy)=\frac{r_{\tau-h}^2(y)}{L_x}P_h(x,dy).
$$
省略 $K,L$ 对 $\tau,h$ 的依赖。由切向范数界及半群求导，
$$
 \|z\|_M\le r_{\tau-h}(Y),\qquad
 E_x z=e^{-\beta h}v_\tau(x),\qquad L_x>0.
$$

定义
$$
 a_x=\frac{E_x[r_{\tau-h}^2(Y)-\|z\|_M^2]}{L_x},\qquad
 b_x=\frac{E_x\|z-E_x z\|_M^2}{L_x},\qquad
 C_{\tau,h}(x)=-\tfrac12\log(1-a_x-b_x)
          +\tfrac12 H(K_x\mid P_h(x,\cdot)).
$$
两项均非负，$1-a_x-b_x=e^{-2\beta h}r_\tau^2(x)/L_x>0$。由定义化简即得
$$
 \boxed{\qquad d_\tau(x)=C_{\tau,h}(x)+\int d_{\tau-h}(y)K_x(dy).\qquad}    \tag{1}
$$
在固定盒时长下，$r_{\tau-h}$ 有界且 $r_{\tau-h}^2|\log r_{\tau-h}|$ 有界，故积分与相对熵有限。真实有号平均 $E_x z$ 若被相反符号严重抵消，$b_x$ 会对这种抵消直接收费。$a_x$ 包含全时段非线性与主动驱动下的实际切向缩短。$K_x$ 是末态幅度的平方偏置，它只用于本篇离散公式，无需与连续径向公式的某一个控制律相同。

## 2. 任意重置与全局上包

把 $T$ 分为若干段，剩余时长 $T=\tau_0>\cdots>\tau_n=0$，$h_i=\tau_i-\tau_{i+1}$。初态按 $\nu(dx)=r_T(x)^2\mu(dx)/A_T$ 取，$A_T=E_\mu r_T^2>0$。记 $d_i$ 为每段**重置前**的 $d_{\tau_i}$。观察当前记录后，可以任选代表场 $x_i$，只须
$$
 d_{\tau_i}(x_i)\le d_i .
$$

然后按 $K_{x_i}$ 生成下一段的起点。归一化方向、场点间距离和水平面的连通性均无附加限制。逐步用 (1) 和 $d_n=0$，得
$$
 \boxed{\quad
 \beta T+\log r_0-\tfrac12\log A_T
 =\tfrac12 H(\nu\mid\mu)
 +E\sum_{i=0}^{n-1}\left[
       d_i-d_{\tau_i}(x_i)+C_{\tau_i,h_i}(x_i)\right].
 \quad}                                                            \tag{2}
$$
各项非负。特别地任一同幅度替换的跳跃项严格为零。该辅助过程不宣称是同一条未经修改的真实物理路径。

给定一个有限标量 $d$，令
$$
 \mathcal C_{\tau,h}(d)=
    \sup_{x:\,d_\tau(x)\le d} C_{\tau,h}(x).
$$
只在可达的 $d$ 上使用。由 (1)，上确界介于 0 和 $d$ 之间。在每一段选使 $C_{\tau_i,h_i}$ 距这一上确界小于任意指定 $\epsilon_i>0$ 的代表。可测选择在这里可直接验证。固定盒内 $r_\tau$ 连续，$P_h$ 作用于有界连续函数仍连续，所以由 (1) 及 $r^2\log r$ 的连续延拓，$C_{\tau,h}$ 在 $r_\tau>0$ 上连续。每个闭球与 $d_\tau\le d$ 的交集紧，相应最大值（空集置为 $-\infty$）对 $d$ 单调，因而可测。按整数半径取并即给 $\mathcal C$。选首个半径使球内最大值足够接近，再逐次细分包住该球的立方体，取首个闭子立方体使交集仍含最大点。每个固定子立方体内的最大值同样单调可测，故递推给出可测的极限点。

## 3. 发散需要在每个选中幅度上同时躲开全部耗散测试

若 $\chi_e$ 发散，按[有号公式第 4 节](SIGNED_PATH_ZH.md)选同一盒列的 $T\to\infty$，使 $\log A_T\ge-o(T)$。任意分段，取 $\sum_i\epsilon_i=o(T)$，采用上述逐段选法，则有
$$
 \frac{H(\nu\mid\mu)}{2T}
 +\frac1T E\sum_i
    \left[d_i-d_{\tau_i}(x_i)+\mathcal C_{\tau_i,h_i}(d_i)\right]
 \le\beta+o(1).                                                     \tag{3}
$$
上确界在期望和求和**里面**。因此，在 $d_i$ 被选定之后，每一个梯度幅度不小于当时幅度的场，不论它在 $\mu$ 下多罕见，都同时受这一标量上包控制。允许只取手头可分析的任意子族给上包下界。

例如令 $r$ 为当前幅度，取任意 $\bar x$ 满足 $r_{\tau_i}(\bar x)\ge r$。则
$$
 \mathcal C_{\tau_i,h_i}(d_i)\ \ge\
 \tfrac12\big[a_{\bar x}+b_{\bar x}
                   +H(K_{\bar x}\mid P_{h_i}(\bar x,\cdot))\big].
$$
也可直接用 (1) 的对数费用。若能在所有可达幅度上、除总长 $o(T)$ 的时段外，找出一个代表使费用至少为 $(\beta+\delta)h_i$，其中 $\delta>0$ 不依赖盒，则 (3) 排除发散。真正的限制是代表场必须达到所要求的原梯度幅度。把任意强耗散场直接当作可达场会漏掉这个条件，故此处没有证明全窗判决。
