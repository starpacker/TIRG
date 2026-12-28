# 高斯读出的分箱尺度与时间方向指数

**结论。** 固定维数、以独立读出噪声标准差为单位时，只要方向后验二矩具有有限幂指数，任意边长 $a=o(1/\sqrt{\log\xi})$ 的规则方格都保留该指数。要求仅保留幂指数时，方格总信息的结论不需要隐藏态矩假设。若再有各阶读出矩次幂增长且 $1/a=\xi^{o(1)}$，最大单格的标准化不平衡平方也保留该指数。存在相对该阈值只差常数倍、却使全部格平均同时为零的例子。

## 1　假设及原导数界的核查

$Z\in\mathbb R^d$，标签 $|s|\le1$ 可随机，$N\sim N(0,I_d)$ 与 **$(Z,s)$ 联合独立**，$Y=Z+N$。记 $m$ 为 $Y$ 密度，$D=m E[s\mid Y]$，$u=D/m$，$f=D/\sqrt m$，$H=\int f^2\le1$。对规则方格 $C$，记 $p_C=\int_C m$，$d_C=\int_C D$，$H_a=\sum_C d_C^2/p_C$。全零情形直接成立，下设 $H>0$。若只要求 $N$ 独立于 $Z$，允许 $s$ 依赖噪声，则连以下导数结论都不保证。

固定坐标，用 $A_j=\partial^j D/(m j!)$，$B_j=\partial^j m/(m j!)$。$j$ 阶导除以 $m$ 分别是 $(-1)^j s\operatorname{He}_j(N_i)$ 和 $(-1)^j\operatorname{He}_j(N_i)$ 给定 $Y$ 的条件平均。对 $1\le j\le k$，二者的 $L^{2k/j}(m)$ 范至多 $(2^k k!)^{j/(2k)}$。这是由 $\operatorname{He}_j(x)=E(x+\mathrm i G)^j$、独立标准正态 $G$ 以及 $E(N_i^2+G^2)^k=2^k k!$ 直接得到的。

$\partial^k f/(k!\sqrt m)$ 是形式乘积 $(\sum A_j t^j)(1+\sum_{j\ge1} B_jt^j)^{-1/2}$ 的 $k$ 次系数。把正整数有序分拆逐项计入，共 $2^k$ 项，二项系数绝对值至多 1。用上述范数与 Hölder，再用 Fourier 插值，有

$$
 \|\partial_i^k f\|_2\le2^k k!\sqrt{2^k k!},\qquad
 \|\nabla f\|_2^2\le8d(k!)^{3/k} H^{1-1/k}.
$$

令 $P$ 为各格常数投影，$\Pi$ 为各格 $\sqrt m$ 张成方向的投影，均用 Lebesgue 二范。由正交收缩及方格的 Poincaré 常数 $a^2/\pi^2$，

$$
 \begin{aligned}
 \sqrt{H-H_a}&=\|(I-\Pi)f\|_2\le\|(I-P)f\|_2+\|(I-\Pi)Pf\|_2,\\
 \|(I-\Pi)Pf\|_2^2
 &\le \frac{a^2}{4\pi^2}\sum_C\int_C f^2\ E_m[|\nabla\log m|^2\mid C]
 \le \frac{a^2}{4\pi^2}H^{1-1/k}(d+2k-2).
 \end{aligned}
$$

第一处先将各格常数的平方乘体积界为 $\int_C f^2$，其夹角正弦平方正好等于 $\int_C|(I-P)\sqrt m|^2/p_C$。第二处用 $|u|\le1$、$\nabla\log m=-E[N\mid Y]$ 及 $E|N|^{2k}=\prod_{j=0}^{k-1}(d+2j)$。故原先的 $13 d a^2 k^3 H^{1-1/k}$ 成立，实际上系数可取 $12.5/\pi^2$。取 $k=\lceil1+\log(1/H)\rceil$，$a=(\log\xi)^{-2}$ 和有限幂假设便给 $H_a/H\to1$。

## 2　更粗的格子仍保留幂指数

以下直接重建有符号密度 $D$，避开 $m^{-1/2}$ 的高阶导。对任意整数 $n\ge1$、$p>1$，设 $r=\sqrt d(n+1)a$，$B_n=4n^2(n+1)$。有

$$
 \boxed{\sqrt H\le B_n^d\left[
 2^{d/(2p)} e^{(p+1)r^2/4} H_a^{(1-1/p)/2}
 +\sum_{j\ge2n}\sqrt{\binom{j+d-1}{d-1}}\frac{r^j}{\sqrt{j!}}
 \right].}\tag{1}
$$

**从格平均重建多项式。** 在一维把目标格化为 $[0,1]$。对次数至多 $2n-1$ 的多项式，先在节点 $-n,\ldots,n$ 插值从 0 积起的原函数，再在 $x\in[0,1]$ 求导。每个节点原函数值是相邻格平均的有向和。因此存在 $c_s(x)$，$-n\le s<n$，使多项式等于各格平均乘 $c_s(x)$ 求和，且 $\sum_s\sup|c_s|\le B_n$。确实，Lagrange 基 $l_k$ 的分母绝对值为 $(n+k)!(n-k)!\ge(n!)^2$，分子求导的每一项绝对值至多 $(n+1)!n!/|k|$，$k\ne0$。于是 $\sum_{k\ne0}|k|\sup|l_k'|\le B_n$。张量化后系数上界为 $B_n^d$，总次数至多 $2n-1$ 均精确。

**重建的余项。** 在 $y$ 处把 $D(y+\delta)$ 展成 Taylor 级数。由高斯卷积它是整函数。任意多重指标都有

$$
 \left\|\partial^\alpha D/\sqrt m\right\|_2\le\sqrt{\alpha!}.
$$

这是条件 Hermite 平均的二范收缩。每一邻格内均有 $|\delta_i|\le(n+1)a$，所以即使取邻格中最坏的点，$j$ 阶的余项除以 $\sqrt{m(y)}$ 后的二范仍至多为
$\sum_{|\alpha|=j}((n+1)a)^j/\sqrt{\alpha!}\le\sqrt{\binom{j+d-1}{d-1}}r^j/\sqrt{j!}$。应用重建公式得到 (1) 的第二项。

**邻格平均的有权范数。** 固定邻格偏移 $v$，对 $y$ 所在的格 $C$，记 $m_v(y)=p_{C+av}/a^d$，$D_v(y)=d_{C+av}/a^d$。则 $\int D_v^2/m_v=H_a$ 且 $|D_v|\le m_v$。Hölder 给

$$
 \int D_v^2/m\le H_a^{1-1/p}\left(\int m_v^{p+1}/m^p\right)^{1/p}.
$$

把 $m_v$ 写成邻格均值，先在该格内用 Jensen，再把相对位移积分范围扩大到 $av+[-a,a]^d$。对固定 $\delta$，$m(y+\delta)/m(y)=E[\exp(-\delta\cdot N-|\delta|^2/2)\mid Y=y]$，故 $\int m(y+\delta)^{p+1}/m(y)^p\,dy\le e^{p(p+1)|\delta|^2/2}$。积分范围扩大的体积因子至多 $2^d$，且 $|\delta|\le r$。代入即得 (1)。

**极限。** 若 $H=\xi^{-\theta+o(1)}$，$0\le\theta<\infty$，$a\sqrt{\log\xi}\to0$，取 $n=\lceil\log\xi\rceil$、$p=1/(a\sqrt n)$。则 $p\to\infty$，$(p+1)r^2=o(n)$，而 $r/\sqrt n\to0$ 使尾和比任意固定负幂更小，直接用 $j!\ge(j/e)^j$ 即可。由 (1) 和 $H_a\le H$ 得

$$
 H_a=\xi^{-\theta+o(1)} .
$$

这个较粗网格的结论只比较幂指数。若另有 $1/a=\xi^{o(1)}$ 和每个固定阶的 $E|Y|^k\le\xi^{o(1)}$，对任意 $\epsilon>0$，取 $k>(\theta+1)/\epsilon$，不与 $[-\xi^\epsilon,\xi^\epsilon]^d$ 相交的各格合计信息至多 $P(|Y|>\xi^\epsilon)=o(H_a)$。其余格数至多 $\xi^{d\epsilon+o(1)}$，再令 $\epsilon\downarrow0$ 得

$$
 \max_C d_C^2/p_C=\xi^{-\theta+o(1)} .
$$

分母只有一次格概率。该结果不保证任一指定格具有此信号，也不免除数据选格后的多重检验。

## 3　边界尺度的反例

令 $d=1$，$\phi_v$ 是方差为 $v$ 的高斯密度，$Z\sim\phi_2$。格为 $[ja,(j+1)a)$。取 $k=2\pi/a$，给定 $Z=z$ 取二元符号标签，其均值为

$$
 \frac{\partial_z\{\phi_1(z)[\cos(2kz)-e^{-k^2}]\}}
 {10(1+k)\phi_2(z)}.
$$

由 $\phi_1/\phi_2=\sqrt2 e^{-z^2/4}$，绝对值小于 1。该均值关于 $z$ 为奇，所以反射交换标签。加入独立标准高斯噪声后，$m=\phi_3$，直接卷积得到

$$
 D(y)=\frac{e^{-k^2}}{10(1+k)}
 \partial_y\{\phi_2(y)[\cos(ky)-1]\}.
$$

原函数在每条格边上为零，故 $H_a=0$。另一方面，正弦平方的加权积分趋于相应权函数积分的一半，低阶项除以 $1+k$ 后趋于零，故 $H\asymp e^{-2k^2}$。取 $a=c/\sqrt{\log\xi}$，$c>0$，即得 $H=\xi^{-8\pi^2/c^2+o(1)}$ 而全部格都失明的例子。所有读出矩恒定。此例只限制一般高斯读出定理，不是原 M1 的动力学反例。

## 4　相对误差的加强

对 $H>0$ 置 $L=\log(1/H)$、$R=\sqrt{1+L}$、$W=1+\log(1+L)$，则还有

$$
 0\le H-H_a\le17d a^2 H R^2 W^2 .\tag{2}
$$

这给出接近第 2 节尺度的相对误差保证。若 $H\ge e^{-k}$，则把 $L$ 换成 $k$ 仍为上包。于是 `main/boxes.md` 的有限格上界中，足以用 $17d a^2(1+k)(1+\log(1+k))^2\le\delta$ 作为另一个可选条件。

固定坐标 $i$。考虑 $L^2(dy)$ 值整函数 $F(z)=D(y+ze_i)/\sqrt{m(y)}$。除以 $\sqrt m$ 后是给定 $Y$ 的 $s e^{-zN_i-z^2/2}$ 条件期望，故 $\|F(z)\|_2\le e^{|z|^2/2}$。对于实数 $x$，将第 2 节邻格比较换为单纯平移即得 $\|F(x)\|_2^2\le H^{1-1/p}e^{(p+1)x^2/2}$。当 $0<|x|\le R$ 时取 $p=R/|x|$，因而 $\log\|F(x)\|_2+L/2\le R|x|$。

对任一范数一的线性泛函 $b$，$v(z)=\log|b(F(z))|+L/2$ 次调和。在上半圆盘 $|z|<R$，取 $0<\arg z<\pi$ 的复对数。调和上界为

$$
 v(z)\le R\left(\Re\left[z+\frac{2\mathrm i}{\pi}z\log(z/R)\right]+2\Im z\right).
$$

直径上右边为 $R|x|$，圆弧上右边除以 $R^2$ 为 $(1-2\vartheta/\pi)\cos\vartheta+2\sin\vartheta\ge1$。后者由关于 $\pi/2$ 对称以及前半段上 $1-\cos\vartheta,2\vartheta/\pi\le\sin\vartheta$ 得到。圆弧上 $v\le(R^2+L)/2$，故边界比较成立。下半圆盘同理。在 $|z|=1/(4RW)$ 上这给

$$
 v(z)\le \frac{3+(2/\pi)(\log4+W-1+\log W)}{4W}\le1 .
$$

Cauchy 导数估计给 $\|\partial_i D/\sqrt m\|_2\le4eRW\sqrt H$。

再看 $g_i=\partial_i\log m$。条件 Jensen 给 $E_m e^{g_i^2/4}\le\sqrt2$，将 $g_i^2$ 换成它的格条件均值也成立。相对于 $m$，概率密度比 $u^2/H$ 不超过 $1/H$，故对上述任一非负变量 $V$ 有 $\int m u^2 V\le4H(L+\log\sqrt2)\le4H R^2$，由指数 Jensen 直接得到。因此 $\|\partial_i f\|_2\le(4e W+1)R\sqrt H$。代回第 1 节的两项投影界，常数至多 $(4e+2)^2/\pi^2<17$，得到 (2)。
