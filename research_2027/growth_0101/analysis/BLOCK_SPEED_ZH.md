# 七个实坐标同时删除时的快照方差与有限时间位移

用[转动割线证明](../phases/SEVEN_ZH.md)和[大幅反馈估计](PATCH_ZH.md)。在原三维 M1 上固定 $\beta=.15625$，$B$ 为零模及整个第一壳。写 $V=R^3,\ D=V^{-1}$，$m=Ex$，$y=x-m,\ s^2=E\|y\|^2=\chi_B/V,\ p^2=E\|E[y\mid Y]\|^2=P_B^{\rm snap}/V$。定义
$$
 U=\ V\int_0^1 E\|x_t-x_0\|^2 dt .
$$
**直接上界。** 常数不随盒子变化，
$$
 \boxed{\qquad \Delta_B\le C\chi_B\le C'(P_B^{\rm snap}+U) .\qquad}       \tag{1}
$$
因此对整个七维块，归一化时间谱若向零频集中，剩余场的一张快照必能解释严格正比例的方差。只需一个单位长度的时间位移，无需追踪长弛豫时间。它既可以用于连续慢化也可以用于相间切换缓慢的情形。

## 1. 把真实短时差分变成同帧估计

令 $J(X)=M(X)-\beta I$，其中 $M=L(X^2-Xy+y^2/3)L/6$ 的两个 $L$ 是被删块的投影。设 $B(X)=Lb(X)$，$F(Y)=B(m+Y)$。按七维割线展开有
$B(X)=F(Y)-J(X)y+O(R^{-1}(1+\|X\|)\|y\|)$。取
$$
 D_h(X)=(P_h x(X)-x)/h,\qquad G_h(Y)=D_h(m+Y).
$$
这里 $P_h$ 是原半群。对固定 $0<h\le1/2$，
$$
 \|D_h\|_2\le C_h\sqrt{U/V},\qquad
 \|G_h\|_2\le C_h s,\qquad
 D_h(X)=G_h(Y)-J(X)y+E_h(X),                                       \tag{2}
$$
$$
 \|E_h\|_2\le C(\sqrt h+R^{-1})s+C e^{-cV},\qquad
 \|G_h(Y)-F(Y)\|\le C\sqrt h(1+Q(X))^j .
$$
函数二范数按稳态取。第一、二式由[位移证明式 (3)](SPEED_ZH.md)同样的时间平均、原流初值 Lipschitz 界和半群收缩得到。$U\ge c$ 也由其中任一零模位移得到。

核对误差。对任一规范长波向量 $e$，空间上确界及一阶导数有统一上界。初态为 $z$ 时 $E_z\|\partial_z X_t\,e-e\|^2\le C t^2(1+Q(z))$，因 $\|Db(X)e\|\le C(1+\sqrt Q)$，可直接沿用位移证明。$B$ 的一阶导数算子范数也至多 $C(1+\sqrt Q)$，且
$$
 \|[DB(X_t)-DB(z)]e\|
 \le C(1+\|X_t\|+\|z\|)\|X_t-z\| .
$$
三次项中用两个长波基函数有界，主动项用物理带宽。由[位移证明](SPEED_ZH.md)中的时间增量和四矩估计，$E_z DB(X_t)\partial_z X_t\,e-DB(z)e$ 的范数至多 $C\sqrt t(1+Q(z))^j$。对时间及从 $m+Y$ 到 $X$ 的线段积分，再作势能尾分割，即得 (2) 中 $E_h$ 的估计。最后一项直接用
$\|B(X_t)-B(z)\|\le C(1+\sqrt{Q(X_t)}+\sqrt{Q(z)})\|X_t-z\|$
在 $z=m+Y$ 上取期望。

## 2. 慢变的方差权怎样穿过矩阵生成元

记 $H(X)$ 为[七维证明式 (7)](../phases/SEVEN_ZH.md)的矩阵正权。$H$ 有界且 Lipschitz，
$$
 \mathcal L H-JH-HJ\preceq-I/3 .
$$
还需要 $\mathcal L H$ 的时间增量界。按该文的等式，
$$
 \mathcal L H = e^{2\beta T} E_X U_T^\top U_T-I-J/2+JH+HJ ,
$$
这里 $U_T$ 仅表示那篇证明的矩阵传播子。与 $H$ 一样，第一项全局 Lipschitz，因为 $T$ 已固定，传播子收缩，$\|\partial M(X)\|\le C(1+\|X\|)$，原流一阶导数有界且正时间的一阶矩上界可积。故 $\mathcal L H$ 的空间差至多为点间距离乘以两点范数的固定多项式。用第 1 节同样的增量估计（此处只需二次能量的有限阶矩，可从 $\mathcal L Z\le C$ 和 $D\|\partial Z\|^2=4DZ$ 得到），有
$$
 \left\| h^{-1}(P_h H-H)(X)-\mathcal L H(X)\right\|
 \le C\sqrt h(1+Q(X))^j .
$$
而平稳性给
$$
 |E[y^\top(P_h H-H)y]|
 =|E[y_0^\top H(X_h)y_0-y_h^\top H(X_h)y_h]|
 \le C s\sqrt{U/V}.
$$
因此
$$
 E[y^\top H J y]\ge s^2/6-C\sqrt h\,s^2-C_h s\sqrt{U/V}-Ce^{-cV}.       \tag{3}
$$

## 3. 反馈去权和结论

把 (2) 代入 (3)。用 $G_h$ 是 $Y$ 的函数，
$$
 \begin{aligned}
 E[y^\top H G_h]
 &\le C_h ps+C E[\|y\|^2\|G_h\|]\\
 &\le C_h ps+C E[\|y\|^2\|F\|]+C\sqrt h\,s^2+Ce^{-cV}.
 \end{aligned}
$$
第一行通过拆出 $H(m+Y)$ 得到。最后按[大幅反馈式 (1)](PATCH_ZH.md)将混合矩限制为 $\epsilon s^2+C_\epsilon(ps+D)$。先取固定小 $\epsilon$ 和 $h$，再取充分大 $R$，吸收 $s^2$ 项，得
$s^2\le C(ps+s\sqrt{U/V}+D)$。由 $U\ge c$ 和 Young 不等式得结论。式 (1) 不声称 $U$ 有体积一致上界，且此处七维正权的证明未覆盖第二深点。
