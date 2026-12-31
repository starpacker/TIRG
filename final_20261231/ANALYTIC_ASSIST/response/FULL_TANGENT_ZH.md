# D-1 补充定理｜原 M1 全切向二次型的体积依赖下界

沿用 RESPONSE_ZH.md 第 1 节的原 M1 系数、记号和尖球截断，$R\ge60$，$V=R^3$，$\beta=-\tau\in[0,.234]$。记

$$
 \mathcal E(u)=E_\mu\left[\|Xu\|_2^2+D\|\partial u\|_{\rm HS}^2+\|\nabla u\|_2^2\right].
$$

**结论。** 存在与 $R,\tau$ 无关的常数 $\kappa_0,\kappa>0$，对所有真实场依赖的全保留空间向量 $u(X)$，

$$
 \mathcal E(u)\ge \kappa_0 R^{-2/3} E_\mu\|u\|_2^2,\qquad
 -\Re E_\mu\langle u,G\mathcal A u\rangle
 \ge (\kappa R^{-2/3}-\beta)M(u). \tag{1}
$$

这里控制完整二范数，允许随机旋转、空间集中和谱边界的高低频混合。$R^{-2/3}$ 是统一下界的量级，不是测出的真实临界指数。它趋于零，故不判定固定负质量区。

本推导接续同目录 TRUE_ADAPTIVE_ZH.md 的条件热噪声估计、[主线 R106](https://github.com/starpacker/TIRG/blob/299830ae836ed6f5930f40aa8b8029b21427f1be/final_20261231/ROUND_106_DIMENSION_FREE_FROZEN_PROFILE_KILLING/REPORT_ZH.md) 和 [R107](https://github.com/starpacker/TIRG/commit/0df2ad8fb43dc1a28489ad8204ab9d3526d3fc8a)。从任意完整初态等到固定正时间，随后只在**单个时间尺度**上做坏集估计。空间小集代价由 Sobolev 支付，状态涨落代价由整段条件 Poincaré 支付。

## 1. 从任意初态进入统一漂移二矩区

令 $W=U_0+C_0\asymp1+\int X^4$，$W\ge1$，其中
$U_0=9\langle X,KX\rangle/2+\tau\|X\|^2/2+\int X^4/72$。
设 $F=\langle b,(I-.15K)^{-1}b\rangle$。由[实际漂移推导](../drift/REPORT_ZH.md) 第 1–2 节及 R107 的生成元恒等式，逐状态有

$$
 LW\le-c_1 W^{3/2}+C,\qquad
 LW\le-c_2 F+C W,\qquad LF\le C(F+W). \tag{2}
$$

具体地，用 $\|\partial U_0\|^2\ge c W^{3/2}-C$、主动漂移平方至多 $CW$ 和 $D\Delta_X U_0\le C W$ 得前两式。末式用 $Db$ 的共同度量、$D\|Db\|_{\rm HS}^2\le C W$ 及 $D\Delta_X b=-NX/(3V)+2a({\rm tr}K/V)e_0$。常数在原窗一致。

从任意点 $x$ 出发，第一式和 Jensen 给 $t\ge1/3$ 时 $E_x W_t\le C$。这是 $y'\le-c_1 y^{3/2}+C$ 从无穷初值的比较界。对 $t\ge2/3$，第二式在 $[t-1/3,t]$ 积分给 $\int_{t-1/3}^t E_x F_s\,ds\le C$。选其中一个 $s$ 使 $E_x F_s\le C$ 后由第三式和 Gronwall 得

$$
 \sup_{x,\ t\ge2/3}E_x\|b(X_t)\|^2\le C. \tag{3}
$$

固定有限维先用径向矩局部化；统一常数是比较后得到的，无需交换无穷初态和期望。

## 2. 任意初态、同一档时间窗的坏集体积

从 $x$ 出发，固定终点 1。记 $z(y)=X_1(y)$，$\bar z(y)=E_x z(y)$，$U=u(X_1)$，$m=E_x U$。$\mathcal E_x$ 表示将 $\mathcal E$ 中的期望换为条件终态期望。用 TRUE_ADAPTIVE_ZH.md 第 4 节给定的光滑归一测试向量 $a_y$，取双归一核 $K_y=a_y^2$。原方程和方向 $u$ 仍用精确尖球。记 $d=10^{-3}$，$n=N/V$。

整段单位时间的转移 Poincaré 常数可取 $C_1=(8/3)(e^{.468}-1)/.468<5$，点值中心二矩至多 $n C_1$，中心四矩至多 $16(n C_1)^2$。取 $0<h\le10^{-7}$，$L_h=h^{-1/10}$。由最后 h 时段的真实增量分解，
$$
 \begin{aligned}
 Q_h(x,y)&=\int_{1-h}^1 E_x\|X_s a_y\|^2ds\\
 &\le4h\int K_y(r)\bar z(r)^2dr+4hn C_1+4h^3 B_h(x,y)+4nh^2,\\
 B_h(x,y)&=h^{-1}\int_{1-h}^1\int K_y(r) E_x|b(X_s)(r)|^2dr\,ds.
 \end{aligned}
$$

其中 $\int B_h\,dy\le C$ 来自 (3)。漂移项是对路径积分用 Cauchy 后再积时间，得到 $h^3 B_h$。中心方差项和热噪声项之和小于 $d/4$。令坏集 $S_x$ 为下列两事件在空间中的并集

$$
 4h^3 B_h>d/4,\qquad
 4h\int_{|r-y|>L_h}K_y(r)\bar z(r)^2dr>d/4 .
$$

由核的平移对称与 Schwartz 尾界，第二个积分再对 y 积分至多 $C L_h^{-20}\|\bar z\|^2$，且 $E_x\|z\|^2\le C$。故对**每一个** x，

$$
 |S_x|\le C(h^3+hL_h^{-20})\le C h^3. \tag{4}
$$

## 3. 好集用噪声或已有势能，坏集用空间代价

在 $y\notin S_x$ 且 $Q_h\le d$ 时，TRUE_ADAPTIVE_ZH.md 第 1–2 节的有号热噪声估计仍成立。梯度重叠只看最后 h，整段的中心四矩和条件方差改用上面的 $C_1$，因此

$$
 h|m(y)|^2\le C E_x[|z(y)U(y)|^2+D|\partial U(y)|^2].
$$

在 $y\notin S_x$ 且 $Q_h>d$ 时，半径 $L_h$ 内的加权 $\bar z^2$ 质量大于 $d/(16h)$。以这份质量归一化平均 $|m(y)|^2\le2|m(r)|^2+2|m(y)-m(r)|^2$，得

$$
 h|m(y)|^2\le(32/d)h^2\int K_y(r)\bar z(r)^2|m(r)|^2dr
       +2h\sup_{|r-y|\le L_h}|m(y)-m(r)|^2.
$$

第一项的空间积分由 $\bar z m=E_x(zU)-E_x[(z-\bar z)(U-m)]$、条件方差和核归一控制在 $C\mathcal E_x$ 内。第二项用同文第 5 节的带限平移上确界，积分至多 $C h L_h^5\|\nabla m\|^2\le C\mathcal E_x$。从而 $h\int_{S_x^c}|m|^2\le C\mathcal E_x$。

坏集上，由三维环面的 Sobolev 不等式（从单位环面换元）和 (4)，

$$
 h\int_{S_x}|m|^2\le h|S_x|^{2/3}\|m\|_6^2
 \le C h^3(\|m\|_2^2+R^2\|\nabla m\|_2^2).
$$

取 $h=h_* R^{-2/3}$。只需选择固定 $0<h_*\le10^{-7}$ 足够小，使 $C h^2\le1/2$，则第一项吸收，第二项由 $h^3R^2=h_*^3$ 一致控制。得到 $h\|m\|_2^2\le C\mathcal E_x$。由整段转移 Poincaré，$E_x\|U-m\|^2\le5D E_x\|\partial U\|_{\rm HS}^2$。因此

$$
 h E_x\|U\|^2\le C\mathcal E_x.
$$

最后对初态取稳态平均，得到 (1) 第一式。第二式由 RESPONSE_ZH.md 式 (1) 及 $G\ge.935 I$ 得到。所有估计对固定 x 下的均值和涨落分别完成，没有将初态平均的小集概率误用为逐起点的小集概率。

## 4. 能得出的物理结论

若 $\lambda_R=\kappa R^{-2/3}-\beta>0$，则对任意光滑 f，用 $u_t=\partial P_t f$ 及固定盒遍历，

$$
 M(u_t)\le e^{-2\lambda_R t}M(\partial f),\qquad
 {\rm Var}_\mu f\le\frac{D}{g\lambda_R} M(\partial f).
$$


第二式由稳态方差恒等式积分得到。因此原半群在中心化 $L^2(\mu)$ 上以至少 $g\lambda_R$ 的速率收缩，适用于任意标量观测。这个结果包括 $\beta=o(R^{-2/3})$ 的路径。对趋零更慢的部分路径，同目录 MIXING_ZH.md 另用长时同步进一步改进。在固定 $\beta=.15625$ 或 $.234$ 时 (1) 的净系数最终为负，不能推断真实动力学在这些点处增长或衰减。这里没有得到裸质量整个扫描区的临界判定。

