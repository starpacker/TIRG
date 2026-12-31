# R115 的标量时钟、真实尾渐近与条件流的约束

承接主线 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md) 与 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md)。原 M1，零外场，$D=V^{-1}$，$a=.18\sqrt3$，$0\le\beta=-\tau\le.234$，实零模 $q=\int X$，边缘密度 p，$m=E q,\ s^2=\operatorname{Var}(q),\ \chi=Vs^2$。记 $Q=\int X^4,\ G=\int|\nabla X|^2$，$k$ 为真实边缘 Stein 核，$\kappa=k/s^2$。本文各渐近未引入新物理积分或确认集信息。

**结果。** 当物理零模 $|q|\to\infty$ 时，
$$
 \boxed{\quad
 \frac{-\log p(q)}{Vq^4}\to\frac1{72},\quad
 \frac{E[Q\mid q]}{q^4}\to1,\quad
 \frac{-D(\log p)'(q)}{q^3}\to\frac1{18},\quad
 \frac{q^2 k(q)}{D}\to18.\quad} \tag{1}
$$
四个极限均对 $R\ge60$ 与质量窗一致。各条件量按几乎处处版本理解。因此 R115 的标量时钟 $T_m$ 每个固定盒都有限。对所有固定有限阶 $r\ge1$ 和充分大固定 $M$，有 $E[|\kappa|^r\mathbf1_{|q|>M}]\le C_r e^{-c V M^4}$。高阶矩是否随体积发散，只需考察有界物理 q 区间，仍可能在标准化变量的尾部遇到密度低谷。

此外，设 $\psi=(-L)^{-1}(q-m)$ 是真实 Poisson 解，$T_q$ 是真实有号积分时钟。则
$$
 \|\kappa\|_{L^2(p)}
 \le\sqrt{T_q/\chi}
     + C\|\psi-E[\psi\mid q]\|_{L^2(\mu)}/s^2+O(e^{-cV}). \tag{2}
$$
这里始终区分真实半群和用边缘密度构造的一维数学半群。

## 1. 尾部势的尖锐系数

沿用 [边缘估计](../fixed_bias/STEIN_TAIL_ZH.md) 的 $W=C_0+9G/2-\beta\|X\|^2/2+Q/72\asymp1+Q$，$C_0$ 固定足够大。令 $g=\partial W,\ A=aP|\nabla X|^2$，则 $b=-g+A$，$\|g\|^2\ge c W^{3/2}-C$，$\|A\|^2+D|\Delta_XW|\le CW$。对任意固定 $\theta\in(0,1)$，
$$
 \frac{L e^{\theta V W}}{\theta V e^{\theta V W}}
 =-(1-\theta)\|g\|^2+\langle A,g\rangle+D\Delta_XW
 \le -c_\theta W^{3/2}+C_\theta .
$$
由凹截断与稳态积分，$E e^{\theta V W}\le e^{C_\theta V}$。用 $W\ge Q/72-.117\sqrt Q$，在给定 $\theta$ 与 1 之间再选稍大的系数，即得
$$
 E \exp(\theta VQ/72)\le\exp(C_\theta V),\qquad 0<\theta<1. \tag{3}
$$
取 $S_0=\partial_q\log\rho$ 为全态密度的零模得分。由终端平移的鞅表示，任意固定 $r<\infty$ 有 $E|\sqrt D S_0|^r\le C_r$。确实，漂移对常数方向的导数 $\beta e_0-PX^2/6$ 的各阶矩由 (3) 支付。记
$$
 h_\theta(q)=p(q) E[\exp(\theta VQ/72)\mid q] .
$$
在零模分部，用 $|\partial_q Q|\le 4Q^{3/4}$ 和 Hölder，选固定 $a_1>1$ 满足 $\theta a_1<1$，于是
$$
 \int |h_\theta'|\le
 E\left[e^{\theta VQ/72}(|S_0|+\theta V Q^{3/4}/18)\right]\le e^{C_\theta V}.
$$
因此 $h_\theta\le e^{C_\theta V}$。令 $l=-D\log p$，用条件 Jensen 得
$$
 q^4\le E[Q\mid q]\le(72/\theta)(l(q)+C_\theta). \tag{4}
$$
取更大常数使 $y=(l+C_\theta)^{1/4}\ge1$。原 q 边缘的零流等式给
$$
 l'(q)=-E[b_0\mid q]=-\beta q+E[\int X^3\mid q]/18-aE[G\mid q].
$$
因 $G\le Q^{1/2}$，由 (4) 有
$$
 |y'|\le (72/\theta)^{3/4}/72+C_\theta/y.
$$
这里 $\beta|q|$ 项由 $|q|\le(72/\theta)^{1/4}y$ 控制。又 $y\ge(\theta/72)^{1/4}|q|$，故第二项从固定紧区向任一侧积分只增 $O_\theta(\log(2+|q|))$。从 $E q^2\le12$ 知固定紧区内有一点 p 有统一正下界，可从该点起积分。由此
$$
 \frac{\theta}{72}\ \le\ \liminf_{|q|\to\infty}\frac{l(q)}{q^4}
 \ \le\ \limsup_{|q|\to\infty}\frac{l(q)}{q^4}\ \le\ \frac1{72\theta^3},
$$
上、下界均一致于体积与参数。最后令 $\theta\uparrow1$，得到 (1) 第一项，再由 (4) 得第二项。这里先固定 $\theta$，未使用对 $\theta\uparrow1$ 一致的指数常数。

## 2. 从条件四阶到得分与 Stein 核

实数恒等式
$$
 x^4-q^4-4q^3(x-q)=(x-q)^2(x^2+2qx+3q^2)\ge(x-q)^4/3
$$
中的线性项对空间积分为零。故 $E[\int|X-q|^4\mid q]=o(q^4)$ 一致成立。由 Hölder，$E[\int X^3\mid q]=q^3+o(|q|^3)$，而 $E[G\mid q]=O(q^2)$。代回 $l'$ 得 (1) 第三项。

写 $F(q)=18D p(q)/q^2$，则在两侧物理尾部
$$
 \frac{-F'(q)}{(q-m)p(q)}=\frac{36D/q^3+18l'(q)/q^2}{q-m}\to1 .
$$
沿正尾向 $+\infty$ 积分，沿负尾向 $-\infty$ 积分，分别使用 $k p$ 的右尾和左尾公式，即得 (1) 第四项。由 $s^2\ge cD$ 和 (3)，标准化核 $\kappa$ 在 $|q|>M$ 的一切固定阶尾矩有开头的指数界。每个固定盒内 p 在紧区有正下界，因此 k 有界。标量 Poisson 测试 $g_m'(q)=V k(q)$ 在两侧按 $18/q^2$ 衰减，原函数有界，可减去标量均值。R115 标量 Poisson 方程和能量计算可用截断再取极限，固定盒无须另加标量二矩有限假设。

另有一个只对固定盒的补充极限。设 $X_c=X-qe_0$，则
$$
 |q|X_c\mid q \ \Longrightarrow\ \mathcal N(0,6D I_{e_0^\perp}),\qquad
 q^2 E[G\mid q]\longrightarrow 6D\,\operatorname{tr}K .
$$
由 CONDITIONAL_OBSTRUCTION_ZH.md 式 (3)，$p_{\rm full}=h e^{-H/D}$。该文构造 H 的每一步保持空间平移不变性，所以 $\partial H(q e_0)$ 只有零模。横向 Hessian 除以 $q^2$ 趋于 $I/6$。与该文式 (8) 同样，沿 $X=qe_0+\eta/|q|$ 用全切片的强凸下界和 $h$ 的有界对数导数即得密度与各阶矩收敛。这里不需要满射条件，因为中心已自动校准。这也说明 CONDITIONAL_ACTIVE_ZH.md 的紧区正下界不能扩展到整条 q 实轴。

## 3. 逐 q 条件化的真实电流矩

为了得到反向不等式 (2)，不能只用无条件的 $E S_0^2\le C V$，因为 k 的二阶权重可能选中很稀有的 q。以下给出新估计
$$
 E[|D S_0|^j+|b_0|^j+|j_0|^j\mid q]\le C_j(1+|q|^{4j}),
 \qquad j_0=b_0-D S_0,\quad 1\le j<\infty . \tag{5}
$$

从真实稳态出发，用单位时间的终端平移，记适应方向与随机积分
$$
 U_t=e_0-t Db(X_t)e_0,\qquad N_1=\int_0^1 U_t\cdot dW_t .
$$
$Db$ 是漂移的 Jacobian。由 $Db\,e_0=\beta e_0-PX^2/6$，有 $[N]_1\le C\int_0^1(1+Q_t)dt$。由 (3)、时间 Jensen、非负指数鞅与 Cauchy，取固定足够小 $\alpha>0$，有
$$
 E e^{2\alpha\sqrt V |N_1|}
 \le 2\big(E e^{8\alpha^2 V[N]_1}\big)^{1/2}\le e^{C V}.
$$
沿 U 的 Malliavin 导数记作 $\mathcal D_U$，作用时不微分 U 这个方向本身。变分方程给 $\mathcal D_U X_t=\sqrt{2D}\,t e_0$。对随机积分本身求导时，需包含被积函数随路径的变化。因 $D^2 b(X)[e_0,e_0]=-X/3$，
$$
 \mathcal D_U N_1=[N]_1+\sqrt{2D}\int_0^1 t^2 X_t\cdot dW_t/3,\qquad
 E|\mathcal D_U N_1|^2\le C.
$$
这里的 $D^2 b$ 表示二阶导数，不是扩散常数的平方。设 $F_\pm=e^{\pm\alpha\sqrt V N_1}$，对实紧支撑光滑 $\phi$ 分部给
$$
 \sqrt{2D}\,E[\phi'(q(X_1))F_\pm]
 =E[\phi(q(X_1)) F_\pm (N_1\mp\alpha\sqrt V\,\mathcal D_U N_1)].
$$
可先对 $N_1$ 作平滑截断，对随机积分用适应过程的导数公式。固定盒的多项式矩与有限时间一阶流界保证所需 Malliavin 正则性。显示的指数矩和二阶矩足以取极限。

因此 $p(q)E[F_\pm\mid q]$ 的弱导数一范数至多 $e^{C V}$，其上确界也至多这个量。另一方面 $-\sqrt{2D}\,S_0(X_1)=E[N_1\mid X_1]$。先对全部终态作条件 Jensen 再对 q 条件化，得到固定 $c>0$ 下
$$
 E[e^{c V|D S_0|}\mid q]\le \frac{e^{C V}}{p(q)}\le e^{C' V(1+|q|^4)}.
$$
最后一步由第 1 节得到的一致 $l$ 上界。对 $Q$ 也有同形式的条件指数界，由 $h_\theta$ 即可。于是从 $C''(1+|q|^4)$ 起积条件指数尾，再用 $|b_0|\le C(1+Q^{3/4})$ 即得 (5)。特别地，电流分量的条件二矩在任何固定紧区间内都一致有界。

## 4. 从真实时钟反向约束标量时钟

令 $u=\partial\psi,\ \bar u=E[u_0\mid q]$，$u_H=u-u_0 e_0$，$\psi_H=\psi-E[\psi\mid q]$，$J_\psi=E[j_0\psi\mid q]$。由 R113 的精确关系 $k=D\bar u+J_\psi$、$E[j_0\mid q]=0$ 及 (5)，对任意固定紧区 $I$ 有
$$
 |J_\psi(q)|\le C_I(E[\psi_H^2\mid q])^{1/2},\qquad q\in I
 \quad\text{几乎处处}.
$$
对 $I=[-M,M]$ 取充分大固定 M，使用第 2 节对 $\kappa$ 的物理尾界，便得
$$
 \|\kappa\|_2\le
 \frac{\|\bar u\|_2}{\chi}+
 C_M\frac{\|\psi_H\|_2}{s^2}+O(e^{-cV}). \tag{6}
$$
由固定盒真实能量式 $E\|u\|^2=\chi T_q$ 得 (2)。此外，令
$$
 \mathcal P_\psi=\frac{E\psi_H^2}{D E\|u_H\|^2}
$$
为实际条件切片上的单个试探 Rayleigh 比。若分母为零，$\psi$ 只依赖 q，此时取 $\mathcal P_\psi=0$。因 $\|\bar u\|_2^2+E\|u_H\|^2\le E\|u\|^2$，对 (6) 右端作二维 Cauchy，有
$$
 \boxed{\quad
 T_m\le(1+O(e^{-cV}))(1+C_M^2 V\mathcal P_\psi)\,T_q .
 \quad} \tag{7}
$$
最后用了 $T_m=\chi\|\kappa\|_2^2$ 及 $\|\kappa\|_2\ge1$。这是非可逆下反向关系，允许代价来自同一个 $\psi$ 的非零模式。若 $T_q=O(\chi)$ 且 $\|\psi_H\|_2=O(s^2)$，则 R115 所需的 $E\kappa^2=O(1)$ 成立。当前没有无条件验证这两个尺度假设。

还可复用 [条件流代价](HIDDEN_COST_ZH.md) 的 $\omega=\min(s^{1/2},s^{3/5}(1+\log V)^{2/5})$。对任何固定 $r>2$，以 $h=(E[j_0^2\mid q])^{1/2}$，$h$ 在 I 内有统一上界，全局二范数至多 $C\omega$。因此
$$
 \|\mathbf1_I J_\psi\|_2
 \le \|\mathbf1_I h\|_{2r/(r-2)}\|\psi_H\|_r
 \le C_{M,r}\omega^{1-2/r}\|\psi_H\|_r .
$$
这允许用高阶可积性减弱 (6) 的条件历史尺度要求。固定盒若没有该 r 阶矩证书，仅使用二阶版本即可。

## 5. 物理紧区内的密度低谷必须付出时钟代价

令 $B(q)=p(q)k(q)=\int_q^\infty(x-m)p(x)dx$，任取固定 M。由第 1 节，$l$ 在 $[-M-1,M+1]$ 一致 Lipschitz，故距离 $1/V$ 以内的边缘密度比一致有界。$B$ 在 m 左侧递增、右侧递减。当 $|q-m|\ge 1/V$，取从 q 朝 m 方向长 $1/V$ 的区间，得
$$
 E k^2=\int B(x)^2/p(x)\,dx\ge \frac{c_M B(q)^2}{V p(q)} .
$$
当 $|q-m|<1/V$，由 $\sup p\le\int|p'|\le(E S_0^2)^{1/2}\le C\sqrt V$，有 $B(m)=E|q-m|/2\ge c/\sqrt V$，因为半径 $c'/\sqrt V$ 的中心区间只能包含至多一半概率。距 m 不超过 $2/V$ 时 $|B(x)-B(m)|\le C V^{-3/2}$，故相同结论在修改固定常数后仍成立。由 $T_m=V E k^2/s^2$ 和 (7) 得
$$
 \boxed{\quad
 T_q(1+C V\mathcal P_\psi)\ge c_M \frac{B(q)^2}{s^2 p(q)}
 \qquad (|q|\le M).
 \quad} \tag{8}
$$
特别地，若某个有界物理位置有 $p(q)\le e^{-a_0 V}$，而两侧仍有足够的实际质量使 $B(q)\ge V^{-b_0}$，$a_0>0,b_0<\infty$ 为固定数，则真实时钟和该条件切片比值不能都只按幂次增长。该结论不假设 q 是 Markov 过程，也没有把静态密度的低谷直接解释为真实动力学时钟。

**限制。** 式 (1)–(8) 没有给出盒长一致的全局 $E\kappa^2$ 上界，可能的障碍精确地保留在有界物理 q 区间与真实历史响应中。没有据此判定固定负质量区的临界性。
