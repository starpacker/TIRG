# 真实有号电流时钟的迹下界与小值方向的计数

原 M1，尖球，零场，$a=.18\sqrt3$，$0\le\beta=-\tau\le.234$。$N$ 为实保留维数，$D=1/V=R^{-3}$。$\rho$ 为真实稳态密度，$S=\partial\log\rho$，$j=b-D S$。定义两个实对称矩阵，以它们在确定性实向量 h 上的二次型表示，
$$
 \begin{aligned}
 h^T\mathsf J h &= V\int_0^\infty
 E[\langle h,j(X_0)\rangle\langle h,j(X_t)\rangle]dt,\\
 h^T\mathsf S h &= V\int_0^\infty
 E[\langle h,D S(X_0)\rangle\langle h,D S(X_t)\rangle]dt.
 \end{aligned}
$$
均取未经绝对值、真实零频的 Green–Kubo 积分。期望由真实稳态出发，电流和得分均已中心化。固定盒的积分收敛见 [固定盒正谱隙](../fixed_test/RESPONSE_WARD_ZH.md)。

**定理。** 任意固定盒有 $\mathsf J+\mathsf S=I$，两者均半正定。对全部充分大的 R 和全质量窗，
$$
 \boxed{\quad
 \frac1N\#\{\operatorname{eig}(\mathsf J)\le\epsilon\}
 \le C(\epsilon^{1/9}+R^{-1}),\qquad 0\le\epsilon\le1 .
 \quad}                                                        \tag{1}
$$
特征值按重数计。对任意确定性正交投影 $\Pi$，若 $\delta=\operatorname{rank}(\Pi)/N\ge C_0/R$，则
$$
 \operatorname{tr}(\Pi\mathsf J)\ge c \delta^{10} N .             \tag{2}
$$
此外，对两个深负点所在的 $[.15625,.234]$ 有显式的
$$
 \operatorname{tr}\mathsf J/N>5\cdot10^{-10}.                    \tag{3}
$$
式 (3) 是保守外包。(1) 排除了正密度的方向集同时出现真实电流有号时钟趋零。它不排除个别低频方向，包括零模。与 [静态耗散](HODGE_ZH.md) 不同，这些结论直接约束积分后的信号，允许不同滞后的正负抵消。

## 1. 电流与得分时钟恰好互补

以 $\mathscr G,\mathcal K$ 表示 [反对称分块](SCHUR_ZH.md) 第 3 节的真实梯度空间和反对称算子。h 也是线性观测 $\langle h,X\rangle$ 的梯度。由生成元分部，
$$
 \partial(-L)^{-1}\langle h,j\rangle=(I-\mathcal K)^{-1}\mathcal K h,\qquad
 \partial(-L)^{-1}\langle h,D S\rangle=-(I-\mathcal K)^{-1}h .
$$
记 $p=(I-\mathcal K)^{-1}h$，则右端分别为 $p-h$ 和 $-p$。它们正交，因为 $p-h=\mathcal K p$。真实稳态能量等式把有号积分乘 V 变成梯度范数平方，故两矩阵半正定且和为 I。

## 2. 用电流 Poisson 梯度直接测试漂移的反对称导数

设 $e_i$ 是实正交 Fourier 基，$K=-\Delta,\ K e_i=k_i e_i$。$P$ 是原保留投影，$M_W u=P(Wu)$。先取 $\Pi$ 为整组共轭 Fourier 频率的投影，保留维数 $m=\delta N$。记
$$
 \psi_i=(-L)^{-1}j_i,\quad U_i=\partial\psi_i,\qquad
 B=\Pi[M_{\eta(X)},K]\Pi ,
$$
其中 $j_i=\langle j,e_i\rangle$，$\eta$ 有界光滑且一、二阶导数有界。对行向量 $B_i$ 使用场坐标内积，则
$$
 \sum_i E\langle\partial j_i,B_i\rangle
  =-\sum_i E\langle U_i,(L^\dagger+Db) B_i\rangle .               \tag{4}
$$
这里各行 $B_i$ 在右侧按列向量作用，$L^\dagger=L-2j\cdot\partial$。式 (4) 的左侧也可直接按分部定义。由于 B 反对称，密度对数的 Hessian 项完全消失，又
$Db-(Db)^T=2a[M_X,K]$。故 (4) 左侧是
$$
 a E\langle B,\Pi[M_X,K]\Pi\rangle_{\rm HS}.                     \tag{5}
$$
没有求逆向漂移的 Jacobian。用 $U_i$ 的稳态能量和 Cauchy，得到
$$
 a^2 |E\langle B,\Pi[M_X,K]\Pi\rangle_{\rm HS}|^2
 \le \operatorname{tr}(\Pi\mathsf J)
         \sum_i E\|(L^\dagger+Db)B_i\|^2 .                        \tag{6}
$$

固定盒的 (4) 先在 $B_i$ 有紧支撑时以分布意义使用
$-\partial L\psi_i=-(L+Db^T)\partial\psi_i$。再乘同一个光滑径向截断保持反对称，令半径趋无穷。[真实密度尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 式 (3) 控制得分和多项式矩，故右侧测试的各截断项在二范数趋零。左侧的对称 Hessian 已在截断前后相消。该证明只用 $\partial\psi_i$ 二范数，不需要预先给出得分 Hessian 的全局估计。

取 $\eta$ 为在 $[-L_0-1,L_0+1]$ 上的截断函数与一个对称概率核的卷积，核支撑 $[-1,1]$，密度不超过 1，$L_0\ge1$。这里截断函数指 $\max(-L_0-1,\min(t,L_0+1))$。则
$$
 |\eta(t)-t|\le(|t|-L_0)_+,\qquad
 \|\eta\|_\infty\le L_0+1,\quad |\eta'|,|\eta''|\le1.
$$
后一个导数界由截断两端的两个单位跳变卷积而来，支撑分离。令 $b^\dagger=2D S-b$，则
$$
 L^\dagger B=\Pi[M_W,K]\Pi,\quad
 W=\eta'(X)b^\dagger+(N/V)\eta''(X).
$$
这是逐空间位置的链式法则。因 $D S$ 与 j 正交，$E\|b^\dagger\|^2=E\|b\|^2\le C$。对任意 W，矩阵元素乘的是 $k_i-k_j$ 或其负值，绝对值不超过 1，故
$$
 \|\Pi[M_W,K]\Pi\|_{\rm HS}^2\le m\|W\|^2
$$
用到了 $\sum_{i\in\Pi}e_i^2=m$。同理，由 $\sum_{i\in\Pi}|\nabla e_i|^2\le m$ 和原全场四阶矩，$E\|Db\,\Pi\|_{\rm HS}^2\le C m$。又 $\|B\|_{\rm op}\le L_0+1$，因 $K$ 可换成 $K-I/2$。从而
$$
 \sum_i E\|(L^\dagger+Db)B_i\|^2\le C m L_0^2.                   \tag{7}
$$

## 3. 任意共轭频率子集的反对称导数不能太小

令保留的共轭频率集合为 $\mathcal I$，$|\mathcal I|=m$。复指数换基不改变 Hilbert–Schmidt 范数，因此
$$
 U_0:= E\|\Pi[M_X,K]\Pi\|_{\rm HS}^2
 =\sum_{\xi,\eta\in\mathcal I,\ |\xi-\eta|\le1}
  (|\xi|^2-|\eta|^2)^2 E|\widehat X(\xi-\eta)|^2.
$$
真实终端平移给每个实基坐标 $E|S_i|^2\le C V$，因为 $\|e_i\|_\infty,\|\nabla e_i\|_\infty\le\sqrt2$，$E\|Db\,e_i\|^2$ 一致有界。再用 $E[S_i\langle e_i,X\rangle]=-1$，所有保留频率均有 $E|\widehat X(\xi)|^2\ge c/V$，非零频率亦可按实共轭对合并。

将 $[-1,1]^3$ 等分为 64 个边长 $1/2$ 的小立方体，边界按固定顺序归属，至少一个立方体中有 $m/64$ 个所选频率。其直径小于 1。对任意固定 $\xi$，完整球中 $||\eta|^2-|\xi|^2|\le h$ 的格点数至多 $C(h+R^{-1})N$。确实把每格扩成边长 $1/R$ 的小立方体，平方半径变化至多 $C/R$，半径平方变量下三维球的体积导数在有界区有上界。取 $h=c_0\delta$ 且 $\delta\ge C_0/R$，先选足够小的 $c_0$ 再选足够大的 $C_0$，使这个数不超过 $m/128$。由此
$$
 U_0\ge c\,m^2\delta^2/V\ge c'\delta^4 N .                       \tag{8}
$$
在 (5) 用截断的误差二矩至多为
$$
 E\|\Pi[M_{\eta(X)-X},K]\Pi\|_{\rm HS}^2
 \le m E\int X^4/L_0^2\le C m/L_0^2 .
$$
取 $L_0=C_1\delta^{-3/2}$，$C_1$ 足够大，使之至多 $U_0/4$。Cauchy 给 (5) 至少为 $a U_0/2$。将 (7)、(8) 代入 (6) 得
$$
 \operatorname{tr}(\Pi\mathsf J)\ge
 c\,\delta^8 N^2/(m L_0^2)=c'\delta^{10}N.
$$

## 4. 特征值计数和显式整球常数

由真实平移对称性，$\mathsf J$ 与所有空间平移交换。它实对称，故在每个非零共轭实频率平面上为常数，在不同频率之间无交叉。取所有特征值不超过 $\epsilon$ 的谱投影，正是第 3 节允许的整组频率集。若其密度达到 $C_0/R$，则 $\epsilon\delta N\ge c\delta^{10}N$，即得 (1)。对任意确定性投影，用从小到大特征值之和给出迹下界即可。完整选取最小特征值对应的共轭对，最后一对若与维数不合至多少取一个方向，增大 $C_0$、减小 c 即得 (2)。

对整球及深负窗，取 $L_0=6$。由 [静态交换子](HODGE_ZH.md) 式 (3) 之后的数值证明，仍因 $|\eta(t)-t|\le(|t|-6)_+$，式 (5) 至少为
$$
 a N(u_*-.0641\sqrt{u_*}),\qquad u_*=.056\cdot.345.
$$
另一方面 [完整漂移矩](../fixed_test/BOCHNER_UPPER_ZH.md) 第 4 节给 $\|b\|_{L^2}<14$，$D E\|Db\|_{\rm HS}^2<35^2$，$4\le N/V\le4.38$。于是 (7) 左端的平方根至多为
$$
 \sqrt N(14+4.38+7\cdot35/2)<141\sqrt N .
$$
由 (6) 和 $a^2=.0972$ 得 (3)。这个正下界针对方向平均的归一化真实积分时钟；它不是低频关键模的下界，不得把它解释为奇异临界熵产生。

**范围与检查。** 无新物理积分，未访问确认集。[check_dynamic_current.py](check_dynamic_current.py) 核对指数、归一化、反对称符号与整球常数。
