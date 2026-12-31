# 固定负质量的真实切向场不能同时低频且延展

原 M1 零外场、尖球截断、$a=.18\sqrt3$、$\beta=-\tau\in[0,.234]$。以下结论包括 $\tau=-.234,-.15625$。全程使用真实稳态和真实梯度演化，只做解析与确定性代数核对。

## 1. 结论

设 $u_t=\partial_X P_t q$，$q=\int X$，$\chi=V\operatorname{Var}_\mu(q)$，
$H=\int_0^\infty E_\mu\|u_t\|_2^2dt=\chi/2$。空间用单位 Haar 平均，记 $\nu=\mu\times dy$。定义

$$
 r(X,y)=\left(H^{-1}\int_0^\infty |u_t(X,y)|^2dt\right)^{1/2},
 \qquad
 d=\left(H^{-1}\int_0^\infty E_\mu\|\nabla_y u_t\|_2^2dt\right)^{1/2}.
$$

这里 $\partial_X$ 是场坐标微分，$\nabla_y$ 是空间梯度。$\|r\|_{2,\nu}=1$，$d^2$ 是灵敏度能量加权的物理波数平方。存在与质量和体积无关的 $C$，对一切充分大的 R，

$$
 \boxed{\quad \|r\|_{1,\nu}\le C\,(d+\chi^{-1})^{1/48}.\quad} \tag{1}
$$

因此若真实 $\chi\to\infty$ 且 $d\to0$，则 $r\to0$ 于概率，而 $r^2$ 的质量必须集中到 $\nu$ 测度趋零的集合。若 $\int r^4d\nu$ 一致有界，则 $\chi\to\infty$ 强制 $\liminf d>0$。此时**必有某个固定物理波数下界以上的整段频带承担非消失的灵敏度比例**。该下界可依赖四阶矩上界。更一般地，

$$
 \operatorname{Ent}_\nu(r^2)\ \ge\ -2\log\|r\|_{1,\nu}
 \ \ge\ \tfrac1{24}\log\frac1{d+\chi^{-1}}-C'.
$$

第一步在概率 $r^2d\nu$ 下对 $1/r$ 用 Jensen。集中结论也可直接取集合 $\{r>\|r\|_1^{-1/2}\}$，其补集上的 $r^2$ 积分至多 $\|r\|_1^{1/2}$。这些命题不需要 $\beta\to0$。它们允许向量在时间、空间和微观状态中任意转动。

## 2. 把真实向量方程写在同一个时间 Hilbert 空间

沿用 [BIAS_ZH](BIAS_ZH.md)、[R106](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_106_DIMENSION_FREE_FROZEN_PROFILE_KILLING/REPORT_ZH.md) 和 [R108](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_108_CONDITIONAL_EXPONENTIAL_DRIFT_FORM/REPORT_ZH.md) 的真实模型。
$K=-\Delta_y$，$P$ 是半径 1 的尖球，$D=1/V$，$L=b\cdot\partial_X+D\Delta_X$。有

$$
 \partial_t u_t= L u_t+Db^*u_t,\qquad
 Db^*u_t=-9Ku_t+\beta u_t-P(X^2u_t)/6-2aP\operatorname{div}_y(u_t\nabla_y X).
 \tag{2}
$$

先取有限 T，令 $H_T=\int_0^T E\|u_t\|^2dt$，
$U=(u_t/\sqrt{H_T})_{0\le t\le T}$ 取值于 $\mathscr H=L^2([0,T],dt)$。
$|\cdot|$ 用于 $\mathscr H$ 范数，向量的 $L^p$ 范数默认取 $\nu$，导数使用 Hilbert–Schmidt 范数。记

$$
 d_T=\|\nabla_y U\|_2,\quad
 \delta=d_T+(1+E\|u_T\|^2)/H_T .
$$

只需证 $\delta\le1$ 时 $\||U|\|_1\le C\delta^{1/48}$。R106 的共同度量二次型对 (2) 积分给

$$
 \|U\|_2=1,\qquad \|XU\|_2+\sqrt D\|\partial_X U\|_2\le C.  \tag{3}
$$

具体可用 $G=I-.065K$，$c=(1-4\cdot.065)/6>0$，
$c\|XU\|_2^2+.935D\|\partial_X U\|_2^2\le \beta+1/(2H_T)$。
另有 $\|X\|_4+\|\nabla_y X\|_4+\|KX\|_4+\|b\|_2\le C$，由 R108 及在整个保留球上等于对应微分符号的光滑乘子得出。下文均不对尖球假定一致 $L^p$ 有界性。

取固定实偶光滑 Fourier 乘子 $\Gamma,\Lambda$，支撑严格位于球内。$\Gamma$ 的符号 $\gamma\ge0$ 非零，支撑在 $1/3<|k|<2/3$，$\Lambda$ 在 $|k|\le1/8$ 上为 1。令

$$
 M=\Gamma U,\quad A=\Lambda U,\quad F_M=\Gamma Db^*U,\quad F_A=\Lambda Db^*U .
$$

这些算子在归一化环面上的卷积核有一致的绝对积分和一阶绝对矩，来自固定 Schwartz 核的周期化。因为 $\Gamma P=\Gamma,\Lambda P=\Lambda$，有

$$
 \|M\|_2+\|U-A\|_2\le C\delta,\qquad
 \|F_M\|_{4/3}+\|F_A\|_{4/3}
 +\sqrt D(\|\partial_X M\|_2+\|\partial_X A\|_2)\le C .  \tag{4}
$$

三次势用 $X^2U=X(XU)$，主动项把散度移到光滑核，再用 $\|U\|_2\|\nabla_y X\|_4$。这一阶选择避免了局域 $X^4 |U|^2$ 假设。

对光滑实函数 $\phi(M,A)$ 只取依赖三个内积 $|M|^2,|A|^2,\langle M,A\rangle$ 的形式，写 $W=(M,A), F=(F_M,F_A)$。若对三个内积的偏导上界为 B，则

$$
 \mathcal T\phi=\phi'(W)[\partial_t W],\qquad
 E_\nu|\mathcal T\phi|\le C B\delta.  \tag{5}
$$

理由是 $\langle M,\partial_t M\rangle$ 在时间 Hilbert 空间中恰是两端平方差的一半，混合内积的两项也合并为端点差。对 $|h(X,y)|\le1$ 的光滑标量测试，用真实稳态 $E_\nu L(h\phi)=0$ 得

$$
 E_\nu h\phi'(W)[F]
 = E_\nu\left[
 h\mathcal T\phi+h D\sum_i\phi''(W)[\partial_i W,\partial_i W]
 +\phi Lh+2D\sum_i\partial_i h\,\partial_i\phi
 \right].                                                   \tag{6}
$$

$\partial_i$ 是场方向导数。对固定盒、有限 T，真实切向流有共同度量上界，进一步变分由此和多项式矩控制，允许先在场坐标截断，再做上述生成元计算。$\phi$ 本身只涉及有限个时间积分的乘积，时间链式法则可直接逐项计算。

## 3. 小壳振幅不允许隐藏大额局域导数

以下三次使用 (6)。所有常数对 $\mathscr H$ 的维数和 T 一致。记 $\partial=\partial_X$。

**第一次。** $h=1$，$\phi=\sqrt{1+|M|^2}$。其一阶导数范数至多 $\min(1,|M|)$，该量的 $L^4$ 范数至多 $C\delta^{1/2}$。Hessian 不小于 $(1+|M|^2)^{-3/2}I$。故

$$
 D E_\nu[\mathbf1_{|M|\le 2}|\partial M|^2]\le C\delta^{1/2}. \tag{7}
$$

**第二次。** 取光滑 $0\le\zeta\le1$，在 $[0,1]$ 上为 1、$[4,\infty)$ 上为 0。写 $C_M=\zeta(|M|^2)M$，$T_M=|C_M|^2$。对 $J\ge1$ 取
$\psi_J(A)=\sqrt{1+|A|^2}\,\zeta(|A|^2/J^2)$。其幅值至多 $C J$，一阶导数有统一界，且

$$
 \psi_J''(A)\ge (1+|A|^2)^{-3/2}I-C J^{-1} I .
$$

在 $|A|\le J$ 用原 Hessian，在过渡带上每个截断导数付 $J^{-1}$，在外侧原下界已至多 $J^{-3}$。用 $h=1,\phi=T_M\psi_J(A)$。三个内积的偏导 $O(J)$。$T_M,T_M'$ 的 $L^4$ 范数为 $O(\delta^{1/2})$，故左端 $O(J\delta^{1/2})$。Hessian 的 MM 项由 (7) 至多 $C J\delta^{1/2}$，MA 项由 (7) 和 (4) 至多 $C\delta^{1/4}$。于是

$$
 D E_\nu\frac{T_M |\partial A|^2}{(1+|A|^2)^{3/2}}
 \le C(J\delta^{1/2}+\delta^{1/4}+J^{-1})
 \le C'\delta^{1/4},\quad J=\delta^{-1/4}.                    \tag{8}
$$

**第三次。** 取 $\Psi(A)=A/\sqrt{1+|A|^2}$，$\phi=\langle C_M,\Psi(A)\rangle$。三个内积的偏导一致有界。左端可替换为 $E_\nu h\langle F_M,\Psi(A)\rangle$，代价 $O(\delta^{1/2})$，因为 $C_M'-I$ 只在 $|M|>1$ 非零，$\|C_M\|_4\le C\delta^{1/2}$。MM 和 MA 项如前。AA 项利用 $|\Psi''(A)|\le C/(1+|A|^2)$ 以及 (8) 与 (4) 的 Cauchy 界，至多 $C\delta^{1/8}$。又 $\|\phi\|_4\le C\delta^{1/2}$。最后的交叉导数中，含 $\partial M$ 的部分由 (7) 控制，含 $\partial A$ 的部分以 $\|C_M\|_4\sqrt D\|\partial A\|_2\sqrt D\|\partial h\|_4$ 控制。综上

$$
 |E_\nu h\langle F_M,\Psi(A)\rangle|
 \le C\left(\delta^{1/8}+\delta^{1/2}\|Lh\|_{4/3}
                +\delta^{1/4}\sqrt D\|\partial h\|_4\right).       \tag{9}
$$

这里的第二次测试支付了方向随场转动的代价，不能只由 $M$ 的小二矩推断其导数很小。

## 4. 内部壳的真实强迫及其反集中

设 $B=\Gamma(2aKX-X^2/6)$。有

$$
 \|F_M-BU\|_1\le C\delta.                                      \tag{10}
$$

线性项由 $\|M\|_2$ 控制。主动项展开为 $2a(KX)U-2a\nabla X\cdot\nabla U$，后项的 $L^1$ 范数至多 $C\delta$。对 $f=2aKX-X^2/6$，用 $\|f\|_2\le C$ 和
$\|U(\cdot-z)-U\|_2\le |z|\,d_T$ 乘光滑壳卷积核的绝对值积分，得到 $\|\Gamma(fU)-U\Gamma f\|_1\le C\delta$。由于 $\|B\|_2\le C$ 和 $\Psi$ 全局 Lipschitz，(9) 左端换成

$$
 \left|E_\nu h B\frac{|U|^2}{\sqrt{1+|U|^2}}\right|
$$

也只付 $O(\delta)$。在 $0<s\le1$ 取 $h=\tanh(B/s)$。逐点 $D\sum_i e_i(y)^2=N/V\le C$，故用光滑核的 $L^1$ 界得到 $\sqrt D\|\partial B\|_4\le C$。由 $LB=2a\Gamma K b-\Gamma(X b)/3$ 得 $\|LB\|_{4/3}\le C$，因为 $\Gamma$ 杀掉常数 Itô 项。于是 $\sqrt D\|\partial h\|_4\le C/s,\ \|Lh\|_{4/3}\le C/s^2$，从而

$$
 E_\nu\left[\mathbf1_{|B|\ge s}\frac{|U|^2}{\sqrt{1+|U|^2}}\right]
 \le C\left(\delta^{1/8}s^{-1}+\delta^{1/2}s^{-3}+\delta^{1/4}s^{-2}\right).
 \tag{11}
$$

反向需要壳强迫的真实小球界

$$
 \nu(|B|\le s)\le C\sqrt{s}.                                 \tag{12}
$$

固定位置 y，令 $e_y=N^{-1/2}\sum_i e_i(y)e_i$，$Y=\sqrt V\langle e_y,X\rangle$，$Z$ 是正交余场。沿 $X=Z+Yv_y$，$v_y=e_y/\sqrt V$，$B(y)$ 为关于 Y 的二次多项式，最高次系数为

$$
 -\frac{\Gamma(v_y^2)(y)}6
 =-\frac1{6NV}\sum_{|j|,|l|\le R}\gamma((j+l)/R).
$$

这是真实球内两重格点和，按黎曼和收敛到严格负数，因为 $\gamma\ge0$ 在开壳的一部分为正。此系数与 y 和 Z 无关。

真实条件密度 $p(Y\mid Z)$ 具有统一的平均总变差界。事实上，[终端平移](BIAS_ZH.md) 取单位 $e_y$、时长 1 和线性时间权。对 Y 的方向得分的二矩至多
$\tfrac12\int_0^1 E\|e_y-t Db(X_t)e_y\|^2dt\le C$。为见最后一步，真实稳态平移不变，$E X(y)^4$ 与 $E|\nabla X(y)|^2$ 逐点一致有界，$\|e_y\|=1,\|\nabla e_y\|\le1$，对投影只用 $L^2$ 收缩。完整场中沿 Y 的得分就是条件密度的该方向得分。于是
$E_Z\sup_Y p(Y\mid Z)\le E_Z\int |\partial_Y p(Y\mid Z)|dY\le C$。对每个 Z，最高次系数绝对值大于固定常数的二次多项式满足 $|B|\le s$ 的总长度至多 $C\sqrt s$。这证明 (12)，不要求条件方差逐个余场统一。

## 5. 合并

取 $s=\delta^{1/12}$。(11) 右端至多 $C\delta^{1/24}$。在 $|B|\ge s$ 上用 Cauchy 和 $E_\nu\sqrt{1+|U|^2}\le\sqrt2$，得该部分 $E_\nu|U|\le C\delta^{1/48}$。在补集用 (12) 与 $\|U\|_2=1$，也得 $Cs^{1/4}=C\delta^{1/48}$。有限时间命题得证。

固定盒令 $T\to\infty$。真实平方恒等式和有限盒遍历给 $H_T\uparrow H=\chi/2$，可沿子列令 $E\|u_T\|^2\to0$。时间积分单调收敛，再除以相应归一化即得 (1)。若 $d\ge c>0$，则因 $|k|\le1$，$|k|\ge c/2$ 的频带至少承担 $3c^2/4$ 的归一化平方质量。

**范围。** 这里是对真实切向演化的必要条件。宏观涨落在低频，不蕴含其对初态的梯度也只在低频。仍可能有总灵敏度的一部分长期停留在固定物理波数，或有灵敏度向罕见区域集中。未由此判定原场非零偏置中心的连续临界性，未给出 Gate D PASS。配套的 `check_leakage.py` 仅核对关键代数和幂次。
