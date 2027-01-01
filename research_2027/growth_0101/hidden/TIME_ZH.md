# 真时间正则性与零模体积幂的改进

沿用[斑块估计](../analysis/PATCH_ZH.md)及[零模体积界](../analysis/GROWTH_ZH.md)的
$V=R^3,D=1/V$，$q$ 是零模，$m=Eq$，$y=q-m$，$Y=X-q$，$F(Y)=b_q(m+Y)$。
设 $s^2=Ey^2$，$p^2=E|E[y\mid Y]|^2$。以下都在原 M1 真实稳态，
$0\le\beta\le.234$，特别包括 $.15625,.234$。
这里 $A$ 为全场势能梯度，$B$ 为其余漂移。

**定理。** 在充分大盒，常数与体积无关，
$$
 \begin{split}
 E\|b(X_t)-b(X_0)\|^2&\le C t^{1/3},\qquad 0<t\le 1,\\
 E|\mathcal L F(X_t)-\mathcal L F(X_0)|^2&\le C t^{1/3},\\
 E F^2&\le C(s^2+p^{14/13}),\\
 \Delta_{\{0\}}\le C\chi_{\{0\}}&\le C'\big[1+V^{3/13}(P_{\{0\}}^{\rm snap})^{10/13}\big].
 \end{split}                                                       \tag{1}
$$
第三行也适用于删去包含第一壳的固定低频块，用向量二范数。
最后一行使用零模割线正权，只在删零模时陈述。

## 1. 全漂移的四阶二范数矩

记 $U=9\|\nabla X\|^2/2+\int X^4/72$，$A=\partial_X U$，
$B=\beta X+aP|\nabla X|^2$，$b=B-A$，$Q=\int X^4$，$J=Db$。
由[漂移估计](../gradient/GAMMA_ZH.md)，
$\mathcal L U\le C-c\|b\|^2$，$E(1+Q)^k(1+\|b\|^2)\le C_k$
对固定 $k$ 成立。后者也可在 $Q$ 的指数尾外直接用
$\|b\|^2\le C V^2(1+Q)^2$，尾内只用二矩。

设 $G=I-.12K$，$M=G^{-1}$，$W=\langle b,M b\rangle$。
[原流度量不等式](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)
$\langle Gv,J^\top v\rangle\le\beta\|v\|_G^2$ 代 $v=Mb$ 给
$\langle Mb,Jb\rangle\le\beta W$。而
$D\|J\|_{\rm HS}^2\le C(1+Q)$，$D\|\Delta_X b\|\le C(1+\|X\|)$
由带内基平方和直接成立。因此
$$
 \mathcal L W
 =2\langle Mb,Jb+D\Delta_X b\rangle+2D\|M^{1/2}J\|_{\rm HS}^2
 \le C(W+1+Q).
$$
对 $UW$ 用稳态方程。因 $\|A\|\le C(1+\sqrt Q+\|b\|)$，
$\|\partial W\|\le C\|J\|_{\rm HS}\|b\|$，交叉项
$2D E|\langle A,\partial W\rangle|\le C$。于是 $E\|b\|^4\le C$。
这里四阶矩是空间二范数的四次方，不要求空间四范数的漂移估计。

## 2. 凸势的真实时间增量

令 $N_t=\sqrt{2D}(W_t^{\rm Br}-W_0^{\rm Br})$ 为原热噪声增量，
$z_t=\int_0^t b(X_r)dr$，$X_t-X_0=N_t+z_t$，
$J_0=D E\operatorname{tr} \partial^2 U$。记
$$
 R(t)=E[U(X_t)-U(X_0)-\langle A(X_0),X_t-X_0\rangle].
$$
每个实标量 $x,d$ 满足
$(x+d)^4-x^4-4x^3d\ge d^4/3$。先在 $X_0+N_t$ 展开增量 $z_t$，
再在 $X_0$ 展开 $N_t$。独立的零均值 Gaussian 热噪声使奇次项均值为零，
二次项正好是 $tJ_0$，四次项非负。因此
$$
 R(t)\ge tJ_0+\frac1{216}E\|z_t\|_4^4
  +E\langle A(X_0+N_t)-A(X_0),z_t\rangle
 \ge tJ_0+c E\|z_t\|_4^4-Ct^{3/2}.                                \tag{2}
$$
末步用 $E\|z_t\|^2\le C t^2$，及由三次差、独立性与逐点噪声方差
$O(t)$ 得到的 $E\|A(X_0+N_t)-A(X_0)\|^2\le C t$。

另一方面 $E\langle A,b\rangle=-J_0$，由稳态及独立增量，
$R(t)=-\int_0^t E\langle A(X_0),b(X_r)\rangle dr$。记
$d(t)=E\|b(X_t)-b(X_0)\|^2$，则
$$
 \frac12\int_0^t d(r)dr
   =tJ_0-R(t)+\int_0^t E\langle B(X_r)-B(X_0),b(X_r)\rangle dr .   \tag{3}
$$
注意式 (2) 的二次热项与这里精确抵消。写 $Z(t)=E\|z_t\|_4^4$，
带限物理导数由光滑外延卷积在 $L^4$ 上一致有界，故由 Hölder
$$
 \|B(X_r)-B(X_0)\|_{L^2(\mu,\mathrm{path};L^2)}
 \le C(r^{1/2}+Z(r)^{1/4}).
$$
合并 (2)、(3)，对 $0<t\le1$ 有
$$
 \int_0^t d(r)dr+Z(t)\le C t^{3/2}+Ct\sup_{0\le r\le t} Z(r)^{1/4}.
$$
先取时间上确界（固定盒有限）并用 Young 得 $\sup_{r\le t}Z(r)\le C t^{4/3}$，
所以 $\int_0^t d(r)dr\le C t^{4/3}$。
由平稳性与三角不等式，$d(t)\le2d(r)+2d(t-r)$，在 $0\le r\le t$
平均即得首行。也得到 $E\|X_t-X_0\|_4^4\le C t^{4/3}$。

## 3. 一次生成元的时间模与插值

记 $A_F(X)=\mathcal L F(X)=\partial_Y F[Hb(X)]+D\Delta_X F$。
三次项的一阶导数差用 $L^4\cdot L^4\subset L^2$，主动项用带内梯度二范数，
迹项至多仿射，故
$$
 \|\partial F_t-\partial F_0\|_{\rm op}
 \le C(1+\|X_t\|_4+\|X_0\|_4)\|X_t-X_0\|_4,\qquad
 D\|\Delta_X F_t-\Delta_X F_0\|\le C\|X_t-X_0\|.
$$
在两个时刻均有 $Q\le K_0$ 时，按第 1、2 节及 Cauchy，
$$
 E[\mathbf1_{\rm good}\|A_F(X_t)-A_F(X_0)\|^2]
 \le C d(t)+C(E\|b\|^4)^{1/2}(E\|X_t-X_0\|_4^4)^{1/2}
      +Ct\le C t^{1/3}.
$$
为使任意小 $t$ 上也一致，可对两个坏事件之外的因子改用更高矩。
具体地 $E(1+Q)^k\|b\|^4\le C_k$，仍由第 1 节和指数尾得到。
对 $\partial F_0(b_t-b_0)$，在高 $Q_0$ 时要避免丢掉 $t$ 的因子。
直接用固定盒多项式差界
$$
 \|A_F(X_t)-A_F(X_0)\|
   \le C V^k(1+\|X_t\|+\|X_0\|)^k\|X_t-X_0\|
$$
即可。这里 $k$ 固定，来自带限上确界 $C\sqrt V\|X\|$，
不要求常数随体积有界。由第 1 节与 Gaussian 增量
$E\|X_t-X_0\|^4\le Ct^2$，另一个因子的四矩限制在坏事件上后
至多 $Ce^{-cV}$，由 Cauchy 得坏事件贡献至多 $Ct e^{-c'V}$。
这证明第二行。

记 $u=\|F\|_{L^2(\mu)}$，用真实半群 $P_t$，
$P_t F-F=\int_0^t P_r A_F\,dr$。条件 Jensen 与第二行给出
$$
 \|A_F\|_{L^2(\mu)}\le 2u/t+C t^{1/6}\le C' u^{1/7}
$$
其中最后取 $t=\min(1,u^{6/7})$，使用 $u\le C$，$u=0$ 时直接取极限。
将此代入[交叉稳态式 (2)](../gradient/GAMMA_ZH.md)，由于
$\|b_x-F\|_{L^2}\le C s$，
$\|\partial F[Hb(X)-Hb(m+Y)]\|_{L^2}\le C s$，得
$$
 u^2\le C(su+s^2+p\,u^{1/7})\le \tfrac12 u^2+C'(s^2+p^{14/13}).
$$
最后对零模用[正权斑块结论式 (2)](../analysis/GROWTH_ZH.md)，得到
$s^2\le C(p u+p s+D)\le s^2/2+C'(p^{20/13}+D)$。
乘以 $V$ 即证 (1)。这里没有得到 $P_{\{0\}}^{\rm snap}$ 的单独阶数。
