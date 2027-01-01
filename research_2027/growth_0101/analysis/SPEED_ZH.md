# 方向增量与真实零模的有限时间位移

固定原 M1、零场和物理驱动，$B=\{0\}$，即只删空间平均 $q$。令
$$
 U_T=\frac VT \int_0^T E_\mu (q_t-q_0)^2 dt,\quad
 H=V E\operatorname{Var}(q\mid Y),\quad P=V\operatorname{Var}E[q\mid Y],
 \quad\chi=P+H .
$$
取充分大而固定的 $T$。两个质量点有以下无条件的体积一致上界
$$
 \begin{array}{ll}
 \beta=.15625:&\boxed{H+\Delta_{\{0\}}\le C U_T},\\
 \beta=.234:&\boxed{\chi\le C(P+U_T)} .
 \end{array}                                                        \tag{1}
$$
第二行也适用于 $0\le\beta\le.234$。以 $\sigma(d\omega)$ 表示 $q$ 的中心化时间谱乘 $V$，则
$$
 U_T=2\int (1-\sin(\omega T)/(\omega T))\,d\sigma
      \asymp\int\min(1,\omega^2 T^2)\,d\sigma .
$$
特别是若方差归一谱集中到零频，第一点 $P/\chi\to1$ 且 $\Delta_{\{0\}}/\chi\to0$，第二点至少 $\liminf P/\chi>0$。不要求振幅趋零、归一化四矩有界或罕见相已消失。这里没有假定实际谱一定集中。

## 1. 两份同快照初态的真实短时差

$Y$ 为非零模，$A=\|Y\|^2$，$Z=\|X\|^2$，$m=Eq$。对于 $X=q+Y$ 和 $X'=q'+Y$ 选两种耦合，一种给定 $Y$ 独立重抽 $q'$，另一种直接令 $q'=m$。写 $\delta=q-q'$，$r^2=E\delta^2$，$P_h$ 为原半群。两种耦合均有
$$
 \begin{split}
 P_h q(X)-P_h q(X') &= (1-h\lambda)\delta+\mathcal E_h,\\
 \lambda &= A/6-\beta+(q^2+qq'+q'^2)/18,\qquad
 \|\mathcal E_h\|_{L^2}\le C h^{3/2}(r+e^{-cV}),\qquad 0<h\le1 .
 \end{split}                                                        \tag{2}
$$
沿两起点间的零模线段对起点 $z$ 取导数。设 $J_{u,t}$ 为原流导数，$v_t=J_{0,t}1$。共同度量给 $\|J_{u,t}\|\le C$ 在单位时长内成立。由 $Db(X)1=\beta-P_{\rm ball}X^2/6$ 和变分常数公式，
$$
 v_t-1=\int_0^t J_{u,t} Db(X_u)1\,du,\quad
 E_z\|v_t-1\|^2\le C t^2(1+Q(z)),\qquad Q=\int X^4 .
$$
$P_{\rm ball}$ 为原尖球，使用[瞬时估计](../gradient/GAMMA_ZH.md)的 $U$ 漂移界，$\sup_{t\le1}E_z Q(X_t)\le C(1+Q(z))$，$\int_0^t E_z\|b(X_u)\|^2du\le C(1+Q(z))$。故
$E_z\|X_t-z\|^2\le Ct(1+Q(z))$，噪声项用 $D$ 乘模数有界。由
$\|\partial b_q(X_t)\|\le C(1+\sqrt{Q(X_t)})$，
$\partial b_q(X_t)1=\beta-Z(X_t)/6$，得到
$$
 |E_z[\partial b_q(X_t)v_t]-(\beta-Z(z)/6)|
 \le C\sqrt t(1+Q(z)).
$$
沿零模线段和时间积分，$Q(z)\le C(1+Q(X)+Q(X'))$，用[势能指数尾](../../collective_0101/analysis/RARE_ZH.md)分割即证 (2)，$q'=m$ 时 $Q(X')\le C(1+Q(X))$。有限盒求导由流界和多项式矩局部化获得。

对任意 $0<h\le T/2$，平稳三角不等式给
$$
 \|P_h q(X)-q\|_{L^2}^2\le E(q_h-q_0)^2\le 8U_T/V .                \tag{3}
$$
在 $h\le t\le T$ 以 $q_t$ 作中间值后平均即可。又 $U_T\ge c_T>0$。固定足够小的 $h$，用 $E_\mu\|\partial P_u q-1\|^2\le Cu^2$ 与原半群鞅等距，
$$
 E\operatorname{Var}(q_h\mid X_0)=2D\int_0^h E\|\partial P_u q\|^2du\ge cDh .
$$
和 (3) 合用即可。

## 2. 第一质量点的同帧双样本

在 $.15625$ 处用[长窗真偏置](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)，取固定大 $T$，任意起点的未来 $T$ 窗平均期望大于 $.47$。若起点 $q<.40$，条件 Jensen 给未来平均平方位移至少 $.07^2$。因此
$$
 \Pr_\mu(q<.40)\le U_T/(.07^2 V).
$$
两条件样本各自都服从真稳态。由[单帧下界](../phases/FRAME_ZH.md)，除去概率 $C e^{-cV}$ 外有 $A>.798$。在 $q,q'\ge.40$ 时，
$$
 \lambda\ge(.798+.40^2)/6-.15625 >.003 .
$$
以势能尾控制无界区域，便得 $E[\lambda\delta^2]\ge .003 r^2-CU_T/V$。将 (2) 与 $\delta$ 配对，用 (3) 分别估计两个真边缘的位移，
$$
 .003 h r^2\le C h U_T/V+C r\sqrt{U_T/V}+C h^{3/2} r^2+C e^{-cV} .
$$
取固定足够小的 $h$，吸收末端的平方项，用 $Vr^2=2H$ 即得 $H\le C U_T$。再用[双帧增量界](../../collective_0101/analysis/RAW_ZH.md)及 $U_T\ge c_T$ 得第一行。只对各自的起点用时间平均，没有假设两份样本在未来仍然共享同一份 $Y$。

## 3. 全窗的均值起点

取 $q'=m$，$r^2=\chi/V$。由[真实割线式 (5)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/SECANT_ZH.md)，$\lambda\ge\ell=Z/24+A/8-\beta$，任意初态的未来 $T$ 窗平均 $E\ell$ 大于 $1/6000$。将 $(q_t-m)^2$ 换为 $(q_0-m)^2$ 时，对有界区间内的 $\ell_t$ 用 Cauchy 和定义，超出固定大阈值时用势能尾，得
$$
 E[\lambda\delta^2]\ge r^2/6000-Cr\sqrt{U_T/V}-Ce^{-cV}.
$$
令 $G_h(Y)=P_h q(m+Y)-m$。它**不读真实零模**，亦不服从稳态双样本公式。但共同度量的初值 Lipschitz 界和半群收缩给 $\|G_h\|_2\le C r$。于是
$|E\delta G_h|\le C r\sqrt{P/V}$。对 (2) 乘 $\delta$ 取期望，得
$$
 h r^2/6000\le C r(\sqrt{P/V}+\sqrt{U_T/V})+C h^{3/2}r^2+C e^{-cV}.
$$
同样先固定小 $h$，再吸收即得 (1) 第二行。这两行仍允许主要由单帧预测贡献的真实慢峰，因而不能单独判定移动临界点。
