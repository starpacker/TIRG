# 低模终点的真实投影恒等式与空间集中

沿用 [LEAKAGE_ZH](LEAKAGE_ZH.md) 的模型和记号。原零外场三维 M1，原球投影，$\beta=-\tau\in[0,.234]$。取任一单位实 Fourier 方向 e，物理波数不超过 $1/8$，包括零模。令
$$
 q_e=\langle e,X\rangle,\quad u_t=\partial_X P_t q_e,\quad
 H=\int_0^\infty E_\mu\|u_t\|^2dt=V\operatorname{Var}_\mu(q_e)/2,
$$
$$
 r(X,y)^2=H^{-1}\int_0^\infty |u_t(X,y)|^2dt,\qquad
 d^2=H^{-1}\int_0^\infty E_\mu\|\nabla_y u_t\|^2dt .
$$

**定理。** 存在与质量、盒长、目标低模无关的 $C,c>0$，使对一切充分大的 R，

$$
 \boxed{\qquad E_\mu\left(\int r(X,y)dy\right)^2\le C d^{1/25},
 \qquad d\ge c R^{-75/76}.\qquad}                             \tag{1}
$$

这里平方在真实状态平均之内。原先对 $\mu\times dy$ 的集中可能全由极罕见的**整个状态**导致。如 $d\to0$，现在即使按灵敏度大小倾斜状态，仍要求**每个入选状态内部的空间集中**在倾斜概率意义下成立。结论不需要易感度先发散。新的输入是低频终点使壳的起始分量恰为零、以早期条件状态作随机归一化，以及三个独立方向的条件得分。

## 1. 投影上的含义

任意随微观状态变化的空间测试 $f(X,y)$，只要 $|f|\le1$，由时间 Hilbert 空间的三角不等式有

$$
 \frac1H\int_0^\infty E_\mu|\langle f(X),u_t(X)\rangle|^2dt
 \le E_\mu\left(\int r\right)^2 .                              \tag{2}
$$

也允许测试另依赖 t，因可先逐点取绝对值再用同一三角不等式。因而 $d\to0$ 时，所有这类测试的归一化投影消失。特别，令 $D_e(k)$ 为对复指数 $e^{ik\cdot y}$ 的左侧，$k\in R^{-1}\mathbb Z^3, |k|\le1$。实际随机灵敏度有

$$
 \sum_k D_e(k)=1,\qquad \sum_k |k|^2D_e(k)=d^2,\qquad
 \sup_k D_e(k)\le C d^{1/25}.                                \tag{3}
$$

所以 $d$ 不能为零。半径 $2d$ 内至少承担 $3/4$ 的平方质量，但其格点数至多 $C(1+Rd)^3$。于是 $1\le C(1+Rd)^3d^{1/25}$。若 $Rd\ge1$ 移项即得 (1) 的下界，$Rd<1$ 对充分大的 R 不可能成立。

若 $d\to0$，记 $m(X)=\int r^2$，在概率 $m\,d\mu$ 下令 $p(y)=r^2/m$。则 $E_{m\mu}(\int\sqrt p)^2\le C d^{1/25}$。即使允许入选状态在原稳态中任意稀有，仍有
$$
 E_{m\mu}\int p\log p\ \ge\ \tfrac1{25}\log(1/d)-C .
$$
这是两次 Jensen。若某一固定数量的 Fourier 方向合计承担正比例，则 (3) 强制 $\liminf d>0$，进而某个固定物理波数以上也承担正比例。

## 2. 在过去时刻归一化，保持真实向量方程

仍先在有限 $[0,T]$ 上令 $H_T=\int_0^T E\|u_t\|^2dt$，
$U=(u_t/\sqrt{H_T})_{0\le t\le T}$。取 $H_T\ge c_0>0$。可统一如此取，因为真实稳态在单位方向 e 上的得分由时长 1 的终端平移给 $D E(\partial_e\log\rho)^2\le C$，其中 $D=1/V$。只需 $E\|Db\,e\|^2\le C$，由真实四阶矩、平移不变性和带限性即得。对 $q_e-Eq_e$ 分部再用 Cauchy 得 $H\ge c>0$。记

$$
 \delta=\|\nabla_y U\|_{2,\mu\times y}+ E\|u_T\|^2/H_T,\qquad
 \sigma=\delta^{1/25}.
$$

只需处理 $0<\delta\le1$。退化时可对 $\delta$ 加任意小正数后取极限。取 $G=I-.065K$，$K=-\Delta_y$，定义
$$
 S(X)=\int_0^T\|u_t(X)\|_G^2dt/H_T.
$$
对固定 X 用向量方程与共同耗散有
$$
 LS\ge -2\beta S-1/H_T .                                    \tag{4}
$$
确实 $Lu_t=\partial_t u_t-Db^*u_t$，场导数平方非负，初端 $\|e\|_G^2\le1$。并且 $.935\int|U|^2dy\le S\le\int|U|^2dy$，$|U|$ 是时间 Hilbert 范数。

从 $x\sim\mu$ 出发，使用实际转移 $X_s$。先只看初态，固定
$$
 N(x)^2=1+\sigma^{-1}\int_\sigma^{2\sigma} P_s S(x)\,ds .
$$
于是 $E_\mu N^2\le2$。由 (4) 的标量比较，将 $s$ 与其后 $v\le 2\sigma$ 比较再对 v 平均，得
$$
 P_s S(x)\le C N(x)^2,\qquad \sigma\le s\le 3\sigma/2.           \tag{5}
$$

取固定光滑概率权重 $\zeta_0$，支撑于 $(1,3/2)$，写 $\zeta_\sigma(s)=\sigma^{-1}\zeta_0(s/\sigma)$。以下 $E_*$ 表示对
$$
 d\mu(x) N(x)^2\,\zeta_\sigma(s)ds\,P_s(x,dX)\,dy
$$
积分。这是质量不超过 2 的正测度。将 [LEAKAGE_ZH](LEAKAGE_ZH.md) 中的 $U,M=\Gamma U,A=\Lambda U,F_M,F_A$ 全部改为**在终态 X 取值再除以 $N(x)$**，以下分别记 $\widetilde U,M,A,F_M,F_A$。$N(x)$ 对 X 的场微分为零。所有对这些量或它们导数的二次齐次式，在 $E_*$ 下正好消去 $N^2$，由稳态直接回到原真实能量界。因此在 $L^p(*)$ 中
$$
 \|\widetilde U\|_2=1,\quad
 \|M\|_2+\|\widetilde U-A\|_2\le C\delta,\quad
 \|X\widetilde U\|_2+\sqrt D\|\partial_X\widetilde U\|_2\le C.
$$
在每个固定 s 上，以 $N^2$ 倾斜后这些估计也成立。

[R108](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_108_CONDITIONAL_EXPONENTIAL_DRIFT_FORM/REPORT_ZH.md) 的比较式 $\tfrac{d}{ds}E_x\mathcal H(X_s)\le-c(E_x\mathcal H)^{4/3}+C$给 $E_x\mathcal H(X_s)\le C(1+s^{-3})$，其中 $\mathcal H\gtrsim\|b\|^2+(1+\int X^4)^{3/2}$。于是
$$
 \|X\|_4+\|\nabla X\|_4+\|KX\|_4\le C\sigma^{-1/2},
 \quad \|b\|_2\le C\sigma^{-3/2},\quad
 \|F_M\|_{4/3}+\|F_A\|_{4/3}\le C\sigma^{-1/2}.                \tag{6}
$$
最后一步仍将 $X^2\widetilde U$ 拆为 $X(X\widetilde U)$，不需要带权局域四次矩。

## 3. 终点投影消去时间边界，保留条件转移的导数项

对 $W=(M,A)$、$F=(F_M,F_A)$ 和 [LEAKAGE_ZH](LEAKAGE_ZH.md) 中式 (6) 的测试，精确等式现在为

$$
\begin{aligned}
 E_* h\phi'(W)[F]
 &=E_*\left[h\mathcal T\phi+hD\sum_i\phi''(W)[\partial_i W,\partial_i W]
   +\phi Lh+2D\sum_i\partial_i h\,\partial_i\phi\right]\\
 &\quad+\int d\mu(x)N(x)^2\int\zeta_\sigma'(s)E_x\int h\phi\,dy\,ds .
\end{aligned} \tag{7}
$$

这就是对真实转移使用 $dP_s/ds=P_s L$ 后分部。$\mathcal T$ 针对敏感度指标 t，$s$ 是另一条实际转移的时间。此处不将倾斜后的分布当成稳态。

用前文相同的三个测试，第一项改用 $\phi_1=\sqrt{1+|M|^2}-1$，另两项为
$\phi_2=T_M\psi_J(A)$ 和 $\phi_3=\langle C_M,\Psi(A)\rangle$。记 $\alpha=(\delta/\sigma)^{1/2}$。为便于复核，逐项列出变化。

* 时间终点 t=T 的贡献依次至多 $C\delta,CJ\delta,C\delta$，因它们对三个内积的导数分别为 $O(1),O(J),O(1)$。**在 t=0 有 $\Gamma e=0$**。三个内积的端点差只留下 $|A|^2$ 的初端 $|\Lambda e|^2/(N^2 H_T)$。$\phi_1$ 对它导数为零，$\phi_2$ 和 $\phi_3$ 的该导数分别至多 $C|M|^2$ 和 $C|M|$，而 $\|\Lambda e\|_\infty\le\sqrt2$。故余项至多 $C\delta^2,C\delta$。此即去掉旧估计中 $1/\chi$ 的关键。
* 最后一项因 $\int|\zeta_\sigma'|\le C/\sigma$，依次至多 $C\delta^2/\sigma,CJ\delta^2/\sigma,C\delta/\sigma$。这里用每个 s 上的二矩，以及 $|\phi_3|\le C|M|$。
* 前两次取 $h=1$。第一次 Hessian 代价为 $D E_*\mathbf1_{|M|\le2}|\partial M|^2\le C\alpha$，其中 $\phi_1'$ 的 $L^4$ 范数至多 $C\delta^{1/2}$，与 (6) 配对。第二次令 $J=\alpha^{-1/2}$，则
$$
 D E_*\frac{T_M|\partial A|^2}{(1+|A|^2)^{3/2}}
 \le C(J\alpha+\sqrt\alpha+J^{-1})\le C'\sqrt\alpha .
$$
* 第三次的 AA 二阶导数项用上式及 Cauchy 付 $C\alpha^{1/4}$，MA 项付 $C\sqrt\alpha$，MM 项付 $C\alpha$。其余项正如前文得到
$$
 |E_* h\langle F_M,\Psi(A)\rangle|
 \le C\left(\alpha^{1/4}+\delta^{1/2}\|Lh\|_{4/3}
               +\sqrt\alpha\sqrt D\|\partial h\|_4\right).      \tag{8}
$$

选壳符号 $\gamma$ 支撑于 $1/3<|k|<2/3$，径向且在 $[.35,.37]$ 为 1。令 $B=\Gamma(2aKX-X^2/6)$，$h=\tanh(B/v)$，$0<v\le1$。与前文相同的空间平移估计给 $\|F_M-B\widetilde U\|_1\le C\delta/\sigma$，将 $\Psi(A)$ 换为 $\Psi(\widetilde U)$ 的代价也至多 $C\delta/\sigma$。由 (6)，$\sqrt D\|\partial B\|_4\le C\sigma^{-1/2}$，
$\|LB\|_{4/3}\le C\sigma^{-2}$。故
$$
 E_*\mathbf1_{|B|\ge v}\frac{|\widetilde U|^2}{\sqrt{1+|\widetilde U|^2}}
 \le C\left(
 \frac{\alpha^{1/4}}v+
 \frac{\delta^{1/2}}{\sigma^2v^2}+
 \frac{\delta^{1/2}}{\sigma v^3}+
 \frac{\sqrt\alpha}{\sqrt\sigma v^2}\right).                      \tag{9}
$$

## 4. 三个正交实方向给条件薄层概率

对每个初态 x，$\sigma\le s\le3\sigma/2$，有
$$
 \int \Pr_x(|B(X_s,y)|\le v)dy\le C v/\sigma .                   \tag{10}
$$

证明时让 $J_i$ 为物理频率靠近 $\pm.18 e_i^{\rm ax}$ 的两个半径 .005 小球中的整数格点指标，三个轴向量取标准坐标轴。$m=|J_i|\asymp V$ 与 i 无关。令 $w_{i,y}(r)=m^{-1/2}\sum_{j\in J_i}e^{ij\cdot(r-y)/R}$，三个方向实且正交归一。异轴相加的物理频率小于 $1/3$，同轴同号落在 $[.35,.37]$，同轴异号小于 $1/3$。因此
$$
 \Gamma(w_{i,y} w_{j,y})(y)=\tfrac m2\mathbf1_{i=j}.
$$
沿 $X=Z+\sum_i Y_i w_{i,y}/\sqrt V$，Z 与三方向正交。故固定余场后
$B(X,y)=b_0-\lambda|Y-c_0|^2$，$\lambda=m/(12V)\ge c>0$，中心和常数可依赖余场。

记 $p(Y\mid Z)$ 是真实转移的条件密度。对每个方向用最后 $s/2$ 的终端平移，时间权从零线性升到 1。由 Itô 等距和条件 Jensen，方向得分二矩对 y 平均后至多
$$
 C/s+C\int_{s/2}^s E_x\int \|Db(X_t) w_{i,y}\|^2dy\,dt\le C/s .
$$
这里 $\int w_{i,y}(r)^2dy=1$，$\int|\nabla w_{i,y}(r)|^2dy\le1$，所以只需 $E_x\int X_t^4\le C(1+t^{-2})$。完整方向得分等于对 Y 的条件得分。此步不假设从 x 出发具有空间平移不变性。

取 $g=\sqrt p$，绕 $c_0$ 用三维球坐标。在每条射线上令 $l(r)=r g(c_0+r\theta)$，则 $|l(r)|^2\le r\int_0^\infty|l'|^2du$，且 $\int_0^\infty |l'|^2dr=\int_0^\infty r^2|\partial_r g|^2dr$，由交叉项分部。因 $\int_{|b_0-\lambda r^2|\le v}r\,dr\le v/\lambda$，薄层概率至多 $(v/\lambda)\int|\nabla_Y g|^2dY$。可先用光滑紧支函数再以 $H^1$ 逼近。对 Z、y 平均并用得分界即得 (10)。

## 5. 回到未倾斜的真实空间投影

写 $f(X)=\int|U(X,y)|dy$，$U$ 此处取原归一化。给定 x、s，在 $P_s(x,dX)dy$ 上对 $|\widetilde U|$ 的积分分成 $|B|<v$ 和其余两块。由 (5)，该条件概率空间上 $E|\widetilde U|^2\le C$。第一块积分的平方由 (10) 和 Cauchy 至多 $Cv/\sigma$。第二块积分的平方由 Cauchy 至多 (9) 左边被积量的条件平均乘 $E\sqrt{1+|\widetilde U|^2}\le C$。再乘 $N(x)^2$ 并平均 x、s，得

$$
 \int\zeta_\sigma(s)E_\mu (P_s f)^2ds
 \le C\left[ v/\sigma+\text{式 (9) 右边四项}\right].              \tag{11}
$$

真实转移 Poincaré 的系数对 $s\le3/2$ 至多 $CsD$，且 $D E_\mu|\partial f|^2\le D E\|\partial U\|^2\le C$，所以
$$
 E_\mu f^2-E_\mu(P_s f)^2=E_\mu\operatorname{Var}_{P_s} f\le C\sigma.
$$
取 $v=\delta^{2/25}$，$\sigma=\delta^{1/25}$，$\alpha=\delta^{12/25}$。式 (9) 四个幂次依次为 $1/25,13/50,11/50,3/50$。合并后 $E_\mu f^2\le C\delta^{1/25}$。固定盒使 $T\to\infty$，由 $H<\infty$ 可沿子列使 $E\|u_T\|^2\to0$，时间积分单调收敛并恢复归一化，得到 (1)。

**边界。** (3) 是实际切向能量的迁移要求。若 $\chi\sim R^{2-\eta}$，仅假设原场的静态低频标度，仍不能推出其梯度也在 $O(1/R)$ 内。该定理已排除梯度局限于固定个最软 Fourier 方向及其平方平均波数为 $O(R^{-2})$ 的方案。它没有排除许多中间尺度共同承担灵敏度，或存在固定物理波数的真实反馈。无新增物理积分、无确认集访问。同目录 `check_projected_ward.py` 复核幂次、球壳代数和投影计数。
