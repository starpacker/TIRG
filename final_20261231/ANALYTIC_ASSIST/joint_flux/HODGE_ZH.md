# 真实电流在主动反馈中可精确消去的分量

原 M1，物理球截断，零外场，$a=.18\sqrt3$，$\beta=-\tau\in[.15625,.234]$，$D=1/V$，$V=R^3$。空间实内积为单位 Haar 积分。记 $K=-\Delta$，P 为原保留投影，$N$ 为实保留维数，
$$
 A=P|\nabla X|^2,\quad H=\tfrac92\langle X,KX\rangle-\tfrac\beta2\|X\|^2+\tfrac1{72}\int X^4,
 \quad b=-\partial H+a A .
$$
令 $\mu$ 是实际稳态，密度 $\rho$，$S=\partial\log\rho$，$j=b-D S$，$\partial$ 表示场坐标导数。本文所有结论针对原固定驱动，未新增积分、取样或访问确认集。

**定理。** 存在与 $\beta$ 无关的 $R_0$，使 $R\ge R_0$ 时
$$
 \boxed{\qquad E_\mu\|j\|^2/a^2>1.5\cdot10^{-6}.\qquad} \tag{1}
$$
因此真实不可逆电流的二阶强度有体积一致正下界。按扩散矩阵 $DI$ 归一的 $D^{-1}E\|j\|^2$ 超过 $1.45\cdot10^{-7}V$。这一强度不能当作低频磁性反馈直接使用。恰恰相反，它必须从能与真实梯度配对的主动项方差中扣除。第 3 节给出同时保留隐流和非零模式的有号代价。

## 1. 主动项的梯度与电流分解

稳态连续方程给 $\operatorname{div}(\rho j)=0$，故 j 与所有平方可积的场梯度正交。在固定盒内，[真实密度尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 式 (3) 允许对多项式增长函数和 $\log\rho$ 先截断再分部。因而
$$
 A=\partial\Phi+j/a,\qquad \Phi=(H+D\log\rho)/a,\qquad
 E\langle A,j\rangle=E\|j\|^2/a. \tag{2}
$$
尤其在完整稳态梯度子空间上的正交投影恰为 $\partial\Phi$。下面用本模型主动项具体的反对称导数证明 (1)。

## 2. 有界反对称试探给出显式下界

取实正交 Fourier 基 $e_i$，$K e_i=k_i e_i$，$0\le k_i\le1$。$M_Y u=P(Yu)$，$\eta(t)=\max(-6,\min(t,6))$。记
$$
 B=[M_{\eta(X)},K],\qquad
 Y_i=-\sum_j(\partial_j B_{ij}+B_{ij}S_j).
$$
这里指标 j 只在求和中用作下标。B 反对称，Y 与任意梯度正交。截断函数可先光滑逼近，$|\eta'|\le1$。用 $\sum_j e_j^2=N,\ \sum_j k_j e_j^2=N\bar k$，$\bar k=\operatorname{tr} K/N$，得到
$$
 \sum_j \partial_j B_{ij}=N(\bar k-k_i)\langle e_i,\eta'(X)\rangle,\qquad
 \|B\|_{\rm op}\le 2\|M_{\eta(X)}\|_{\rm op}\|K-I/2\|_{\rm op}\le6 .
$$
写 $z=E\|X\|^2$、$d=E\int X^4-z^2$。由 [真实 Bochner 估计](../fixed_test/BOCHNER_UPPER_ZH.md) 式 (1)、(2) 和 [时钟间隙](../fixed_bias/CLOCK_GAP_ZH.md) 式 (2)，对充分大 R 有
$$
 z<6.1,\qquad d\le12.5+3.5(z-6\beta-1.04)<27,\qquad
 E\|S\|^2/N^2=\frac{9\bar k+z/6-\beta}{N/V}<1.22^2 .
$$
最后一式用 $z/6-\beta<.778,\ \bar k\to3/5,\ N/V\to4\pi/3$。故 $\|Y\|_{L^2(\mu)}\le(1+6\cdot1.22)N$。

主动项的真实导数是
$$
 DA=M_{KX}+M_X K-K M_X,\qquad DA-(DA)^T=2[M_X,K].
$$
这里 $DA$ 仅指 Jacobian。分部和 (2) 给
$$
 \frac{E\langle Y,j\rangle}{a}
 = E\langle Y,A\rangle
 = E\sum_{i,j}B_{ij}\partial_j A_i
 = N E\langle \eta(X), W X\rangle,                              \tag{3}
$$
其中 W 是实偶 Fourier 乘子，对每个保留频率 $\xi$，
$$
 w_R(\xi)=\frac1N\sum_{|p|,|p-\xi|\le1} (|p|^2-|p-\xi|^2)^2,\qquad
 p\in R^{-1}\mathbb Z^3 .
$$
最后一步可在复指数基上作 Hilbert–Schmidt 配对，实正交和复酉换基给同一数值。大盒上一致有
$$
 .056|\xi|^2\le w_R(\xi)\le .08.                              \tag{4}
$$
对 $\xi=0$ 直接成立。其余频率把和除以 $|\xi|^2$，被积函数为 $(2p\cdot \xi/|\xi|-|\xi|)^2$，在有界域上一致 Lipschitz。两个球面的边界格总体积一致为 $O(R^{-1})$，故 Riemann 极限误差体积一致趋零。记 $r=|\xi|,\ h=1-r/2$，把中心移至 $\xi/2$，沿轴积分得到
$$
 \frac{w_R(\xi)}{r^2}
 =6\int_0^h t^2(1-(t+r/2)^2)\,dt+o(1)
 =h^4(5-h)/5+o(1).
$$
主项最小为 $.05625$，乘 $r^2$ 后最大值小于 $.077$，后者由同目录脚本按有理网格外包。

由 [热梯度界](../fixed_bias/THERMAL_ZH.md)，对 $U=E\langle X,WX\rangle$ 有 $U\ge .056\cdot .345=:u_*$。对 $|t|\ge6$，
$$
 |t|-6\le \frac{t^2-z}{2(6+\sqrt{36-z})}.
$$
这是以 $|t|=6+\sqrt{36-z}$ 为中心的平方。结合 $E\|WX\|^2\le .08 U$ 得
$$
 E\langle\eta(X),WX\rangle\ge U-
 \frac{\sqrt{.08\cdot27}}{2(6+\sqrt{36-6.1})}\sqrt U\ge u_*-.0641\sqrt{u_*}.
$$
右端为正，中间式随 $U\ge u_*$ 单调递增。代入 (3) 并用 Cauchy 得
$$
 E\|j\|^2/a^2\ge
 \left(\frac{u_*-.0641\sqrt{u_*}}{1+6\cdot1.22}\right)^2
 >1.5\cdot10^{-6}.
$$

## 3. 真实隐流与两种梯度反馈的联合有号界

沿用 [真实通量](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 的 $q=\int X,\ m=Eq,\ s^2=\operatorname{Var}(q),\ \chi=Vs^2,\ \psi=(-L)^{-1}(q-m),\ u=\partial\psi$。写
$$
 g(q)=E[\langle A,e_0\rangle\mid q],\quad z_q=E[\|X\|^2\mid q],\quad
 r(q)=\frac{k(q)-J_\psi(q)}{s^2}=\frac{E[u_0\mid q]}{\chi},\quad
 w=u-\chi r(q)e_0.
$$
这里 $e_0=1$，k 为真实边缘的 Stein 核，$J_\psi=E[j_0\psi\mid q]$。任取实数 $c,l$，定义
$$
 \begin{aligned}
 H_{c,l}&=c(A-ge_0)+l(PX^2-z_q e_0),\\
 b_{c,l}&=cR_a/\chi+6l/\chi-E[(c g+l(z_q-6\beta)) r].
 \end{aligned}
$$
则
$$
 \boxed{\quad
 |b_{c,l}|^2
 \le\big(E\|H_{c,l}\|^2-c^2 E\|j\|^2/a^2\big)
           \big(T_q/\chi-E r^2\big) .
 \quad}                                                      \tag{5}
$$
$T_q$ 只取真实有号时钟。证明用 $E[j_0\mid q]=0$ 及 $PX^2=\partial(\int X^3/3)$。由 (2)，在梯度子空间内的投影是 $H_{c,l}-c j/a$，其范数平方正好是第一因子。又 $w$ 是真梯度，$E\|w\|^2/\chi^2=T_q/\chi-E r^2$。由原常平移 Ward 等式 $E\langle PX^2,u\rangle=6+6\beta R_F,\ R_F/\chi=E r$，两个向量配对恰为 $b_{c,l}$ 乘 $\chi$。应用 Cauchy 即证。

例如如果 $R_a=o(\chi)$、$\chi\to\infty$，那么对 $c=1$ 和任意 l，必须有
$$
 |E[(g+l(z_q-6\beta))(k-J_\psi)]|/s^2
 \le \sqrt{E\|H_{1,l}\|^2-1.5\cdot10^{-6}}\,
          \sqrt{T_q/\chi-E r^2}+o(1).
$$
这个式子允许保留电流的实际符号，与把两项各自取绝对值的界相比，可同时用全部 l 检验。同样可以把 $g,z_q$ 换成无条件均值，把 r 换成 $R_F/\chi$，相应改成无条件正交分解。该定理没有证实上述必要条件被违反，未据此判定临界性。
