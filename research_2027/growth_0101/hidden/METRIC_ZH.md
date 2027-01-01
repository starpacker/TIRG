# 原主动项的时间模与零模体积幂

接续 [TIME_ZH.md](TIME_ZH.md)。保持其中 $A=\partial U$、$B=b+A$、
$d(t)=E\|b_t-b_0\|^2$、$z_t=\int_0^t b_r dr$、$Z(t)=E\|z_t\|_4^4$ 的记号。
这里下标是时刻，空间平均仍用 Haar 概率测度。

**结论。** 原模型固定驱动，$0\le\beta\le.234$，包括两深点。
对 $0<t\le1$，有
$$
 \begin{aligned}
 d(t)+E\|\mathcal L F_t-\mathcal L F_0\|^2
    &\le C t^{3/5},\qquad E\|X_t-X_0\|_4^4\le C t^{8/5},\\
 E\|F\|^2&\le C(s^2+p^{26/23}),\\
 \Delta_{\{0\}}\le C\chi_{\{0\}}&\le C'\big[1+V^{5/23}(P_{\{0\}}^{\rm snap})^{18/23}\big].
 \end{aligned}                                                     \tag{1}
$$
前两行也允许固定维低频块。最后一行只删零模。这里的指数是上界，
未赋予任何观测量一个假定的实际临界指数。

## 1. 在一段共同度量上控制主动项

令 $c\in[1/14,1/5]$，$G_c=I-cK$，$v_c=G_c^{-1} b$，$J=Db$。
对实带内 $v$，
$$
 \int X^2 v K v=\|\nabla(Xv)\|^2-\|v\nabla X\|^2
 \le4\|Xv\|^2-\|v\nabla X\|^2,
$$
因为 $Xv$ 带宽至多 2。按 $J$ 的显式公式，
$$
 \begin{split}
 \langle G_c v,J^\top v\rangle-\beta\|v\|_{G_c}^2
 \le{}&-9\|\nabla v\|_{G_c}^2-(1-4c)\|Xv\|^2/6-c\|v\nabla X\|^2/6\\
       &+2a\|v\nabla X\|\|\nabla G_c v\|.
 \end{split}
$$
$\|\nabla G_c v\|\le\|\nabla v\|_{G_c}$，且 $9c/6\ge3/28>a^2=.0972$，
故右端至多 $-c_*\|v\nabla X\|^2$，$c_*>0$ 一致。
代 $v=v_c$，用 [TIME_ZH.md](TIME_ZH.md) 第 1 节对
$\langle b,G_c^{-1}b\rangle$ 的稳态公式，保留这个负项，得
$$
             \sup_{1/14\le c\le1/5} E\|v_c\nabla X\|^2\le C .       \tag{2}
$$

## 2. 只对初时配对作插值

写 $W(t)=t+Z(t)^{1/2}$，$\delta B=B_t-B_0$。上一文已得
$\|\delta B\|_{L^2(\mu,\mathrm{path};L^2)}\le C\sqrt{W(t)}$。
考虑
$$
 \Phi_t(c)=E\langle\delta B,G_c^{-1}b_0\rangle.
$$
把 $\delta B$ 展成 $X_t-X_0=N_t+z_t$ 的一次和二次项。
一次项中的 $N_t$ 独立于初态且均值为零。其余一次项由 (2) 与
$E\|z_t\|^2\le Ct^2$ 以及带限性控制，二次项用
$E\|X_t-X_0\|_4^4\le C(t^2+Z(t))$。因而
$$
       |\Phi_t(c)|\le C W(t),\qquad 1/14\le c\le 1/5 .               \tag{3}
$$
所需的是 $c=0$。取 $n\ge1$ 个 Chebyshev 零点
$\cos((2j-1)\pi/(2n))$ 仿射变换到此区间为 $c_j$。
记 $l_j$ 为 Lagrange 基函数。$c=0$ 在标准坐标中是 $x_*=-19/9$。
由 $|T_n'(x_j)|\ge n$ 及
$|x_*|+\sqrt{x_*^2-1}<4$，
$$
 \sum_j |l_j(0)|\le C4^n .
$$
而对任一实际 $K$ 本征值 $k\in[0,1]$，
$$
 \left|1-\sum_j\frac{l_j(0)}{1-c_j k}\right|
     =\prod_j\frac{c_j k}{1-c_j k}\le 4^{-n}.
$$
等式由将有理函数插值余项乘以 $1-ck$ 后比较各零点可得，$k=0$ 直接成立。
据谱定理，余项在算子范数上也至多 $4^{-n}$，故
$$
 |\Phi_t(0)|\le C\big(4^n W(t)+4^{-n}\sqrt{W(t)}\big)\le C W(t)^{3/4}. \tag{4}
$$
对 $W(t)<1$ 选择 $4^n$ 与 $W(t)^{-1/4}$ 可比，对其余情形直接作 Cauchy。
只在 (4) 中外推初时项，避免给速度增量的二次估计乘上 $4^n$。

## 3. 热项余量与速度的自洽界

记 $D_t=\int_0^t d(r)dr$，它与扩散常数 $D$ 不同。
在上一文式 (2) 的余项中写
$z_t=t b_0+\int_0^t (b_r-b_0)dr$。
由三次势梯度和独立噪声，
$\|E[A(X_0+N_t)-A(X_0)\mid X_0]\|\le Ct\|X_0\|$。
因此与 $t b_0$ 的配对为 $O(t^2)$，
剩余配对至多 $C\sqrt t\sqrt{tD_t}\le D_t/8+Ct^2$。
这将上一文式 (2) 改进为
$$
 R(t)\ge t J_0+c_1 Z(t)-D_t/8-Ct^2.
$$
在上一文式 (3) 中，$E\langle\delta B,b_t\rangle$ 除去 $\Phi_t(0)$ 的部分
至多 $C\sqrt{W(t)d(t)}\le d(t)/8+C W(t)$。
结合 (4)，利用 $W(t)\le C$，得到
$$
 D_t+Z(t)\le C t^2+C\int_0^t W(r)^{3/4}dr
 \le C t^{7/4}+C t\sup_{0\le r\le t} Z(r)^{3/8}.
$$
对时间先取上确界后用 Young，右侧可控为 $Ct^{8/5}$。
于是 $d(t)\le 4 D_t/t\le C t^{3/5}$，且场增量四矩界随之成立。
按上一文第 3 节逐项代入，得
$E\|\mathcal L F_t-\mathcal L F_0\|^2\le C(t^{3/5}+t^{4/5}+t)$。
令 $u=\|F\|_{L^2(\mu)}$，半群插值取 $t=\min(1,u^{10/13})$ 得
$\|\mathcal L F\|_{L^2(\mu)}\le C u^{3/13}$。于是
$u^2\le C(s^2+p\,u^{3/13})$，再用零模正权式
$s^2\le C(p u+p s+D)$，立即得 (1)。
