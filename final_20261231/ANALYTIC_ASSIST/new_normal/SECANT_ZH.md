# 全深质量零模的全局割线收缩，及仅由非零模重建零模

原 M1、固定驱动 $a=.18\sqrt3$、三维尖球、零外场，$0\le\beta=-\tau\le.234$，$D=1/V=R^{-3}$，空间 Haar 平均。以下常数对充分大的盒和整个质量区间一致。无时间标度、无易感度响应比、无归一化零模分布假设。

## 1. 新结论

记原场及其非零模为
$$
 q=\int X,\qquad \psi=X-q,\qquad A=\int\psi^2,\qquad Z=\int X^2=q^2+A,\qquad
 F=a\int|\nabla\psi|^2-\frac1{18}\int\psi^3 .
$$
**只需非零模给出的两个标量 $A,F$**。真实方程逐路径为
$$
 dq_t=f_t(q_t)dt+\sqrt{2D}\,dW_{0,t},\qquad
 f_t(v)=(\beta-A_t/6)v-v^3/18+F_t .
$$
对任意实数 $v$，包括随时间变化和状态选择的值，割线满足
$$
 f_t(q_t)-f_t(v)=-\lambda_t(v)(q_t-v),\quad
 \lambda_t(v)=A_t/6-\beta+(q_t^2+q_t v+v^2)/18
 \ge \ell(X_t)=\frac{Z_t+3A_t}{24}-\beta .                           \tag{1}
$$
因 $q^2+qv+v^2=3q^2/4+(v+q/2)^2$。下界对所有 $v$ 同时成立。

**真实重建定理。** 从时刻 $t-L$ 的常数 $m=E_\mu q$ 出发，只输入此后真实 $A,F$ 的历史，解无噪声标量方程
$$
 \dot v_s=f_s(v_s),\qquad v_{t-L}=m .
$$
它的末值 $\widehat q_{t,L}=v_t$ 在原稳态满足
$$
 \boxed{\quad E_\mu|q_t-\widehat q_{t,L}|^2
        \le C e^{-cL}\operatorname{Var}_\mu q+C/V .\quad}             \tag{2}
$$
此处 $\mu$ 表示原过程的真实平稳律。若 $\chi=V\operatorname{Var}q\to\infty$，先选足够长但固定的物理窗口，就能把相对均方误差压到任意指定正数以下。取 $L\ge c^{-1}\log(1+\chi)$ 可达 $O(1/V)$ 的绝对均方误差。若无需固定窗口相对精度，初值可直接取 0，$L$ 取充分大常数倍的 $\log V$，仍得后一个误差界。两个输入本身由原有反馈决定，未把非零模解释成外加独立信号。

**等时有号定理。** 存在仅由原转移律确定、满足 $1/4\le H(X)\le C$ 的静态正权。设 $\nu=H\mu/E_\mu H$，$b=E_\nu q$，则
$$
 \boxed{\quad \operatorname{Cov}_\nu\big(q,F-b A/6\big)
        \ge c_1\operatorname{Var}_\nu q-C_1/V .\quad}                \tag{3}
$$
因此在**原**稳态有
$$
 V\operatorname{Var}_\mu q\ \le\ C_2(1+V\operatorname{Var}_\mu(F-b A/6)).
                                                                            \tag{4}
$$
式 (3) 有准确符号，所用权不能直接抹掉。式 (4) 无需改变测量律。若 $\chi$ 发散，一个完全不含零模的等时力本身就必须有同级或更大的归一化方差。加上 (2)，既不能只靠零模自身的多稳态，也不能只靠其直接布朗驱动来解释临界发散。

## 2. 最差割线的长时下界

需证对任何完整初态 $x$，充分大 $R,T$ 有
$$
 E_x\fint_0^T (Z_s+3A_s)\,ds>24\beta+.004 .                          \tag{5}
$$
此处 $\fint$ 表示时段平均。单独采用 $Z$ 的下界不足以证明 (5)，因为当前要比较有限幅度的非线性轨道。

反设有 $R,T\to\infty$ 的违反序列。舍掉首个时间单位只会使左侧上限至多多出 $o(1)$，因为被积量非负。沿子列使用[单点证书](../fixed_bias/BIAS_ZH.md)的任意初态时间平均极限，写
$$
 z=\langle Z\rangle,\quad A_*=\langle A\rangle,\quad
 d=\left\langle\int X^4\right\rangle-z^2,\quad
 g=\left\langle\int|\nabla X|^2\right\rangle,\qquad r=z-6\beta .
$$
尖括号含真实噪声期望与时间平均，$\beta$ 在此表示子列极限。[时钟间隙](../fixed_bias/CLOCK_GAP_ZH.md)第 1 节给出
$$
 r\ge1.04,\qquad d\le12.5+3.5(r-1.04) .
$$
第二项同样适用于这里的长窗极限。该节对 $d$ 的证明只用单点证书的 $g\ge H_{\rm score}$、式 (5) 的四阶上界及 $\langle q\rangle\le.75+z/3$，这些都在舍去首段的任意初态极限成立。此处 $H_{\rm score}$ 为原文热平移下界，与下文的 $H(X)$ 区分。另有 $g\le z$，由频带直接得到。违反 (5) 意味着
$$
 r+3A_*\le18\beta+.004\le4.216 .
$$

现在只用非零模热平移，保留其完整谱。对实 Fourier 坐标 $i\ne0$，沿用单点证书第 2 节的终端积分 $Z_i^{\rm sc}$，令 $k$ 为物理频率模平方。该积分满足 $E[Z_i^{\rm sc}X_i]=1$。对每个壳取正权 $d_i$，总平方非负给出
$$
 E A\ge \frac2V\sum_{i\ne0}d_i-\frac1{V^2}\sum_{i\ne0}d_i^2 E[(Z_i^{\rm sc})^2].
$$
先取固定末窗、固定有限壳，再取长窗大盒极限、再让末窗趋于无穷。如单点证书式 (3)，在等半径壳平均后 $E[(Z_i^{\rm sc})^2]/V$ 用以下量上包，
$$
 I(k,\omega)=\frac{(9k+r/6+\omega)^2+d/36+4a^2 k g/3}{4\omega}.
$$
这里等半径合计后才能用方向对称性，未对单方向假定稳态各向同性。被去掉的零坐标只占一个格点。固定子列极限后可由分段常数一致逼近任意连续正权和连续正 $\omega$。先选 $\omega$ 使 $I$ 最小，再取权为该最小值倒数，得到
$$
 A_*\ \ge\ 4\pi\int_0^1
 \frac{2u^2\,du}{x+\sqrt{x^2+d/36+4a^2u^2 g/3}},
 \qquad x=9u^2+r/6.                                                     \tag{6}
$$
正性和连续逼近可由 $r\ge1.04$ 保证。这是原噪声的积分分部不等式，不使用 Gaussian 稳态。

[整数复核](check_secant.py)在 $1.04\le r\le4.216$ 上给出 $r+3A_*>4.216$，矛盾。具体地，若 $l/1000\le r\le h/1000$，用 $r\le h/1000$，$d\le12.5+3.5(h/1000-1.04)$，$g\le h/1000+1.404$，$4a^2/3=.1296$。把单位半径分 8192 段，对 (6) 的分母用每段半径上端点，径向体积精确乘立方差，$4\pi/3>4.18878$。所有除法和平方根都向外取整。脚本的 56 个区间最小下界向下截至六位小数为 $4.218456$。这只复核无数据的确定性不等式。

## 3. 在同一原路径上构造静态正权

选定满足 (5) 的固定大时长 $T$。在每个给定初态下
$$
 J_T=\left(\fint_0^T(Z_s+3A_s)ds\right)^{1/2}
$$
对 Brownian 的 Cameron–Martin 平移有 $C_T/\sqrt V$ 一致 Lipschitz 上界。确实，$J_T$ 是 $X$ 在零模权 1、非零模权 4 的路径二范数。用[均方场定理](../fixed_bias/ENERGY_ZH.md)第 2 节的真实同步差共同度量，只需给其 Lipschitz 常数乘 2。故 $\operatorname{Var}_x J_T\le C_T^2/V$ 且
$$
 \sup_x\Pr_x\{J_T^2<24\beta+.002\}\le e^{-\kappa_T V}
$$
对充分大盒成立。取 $T$ 足够大使 $e^{-2T\cdot.002/24}<1/4$，再取盒长足够大。由 $\ell\ge-\beta$ 有
$$
 S_T1(x)=E_x\exp\!\left[-2\int_0^T\ell(X_s)ds\right]
 \le e^{-2T\cdot.002/24}+e^{.468 T-\kappa_T V}\le1/2 .
$$
令
$$
 H(x)=1/4+\int_0^T S_t1(x)dt .
$$
对原生成元 $\mathcal L$ 有
$$
 1/4\le H\le C,\qquad
 (\mathcal L-2\ell)H=S_T1-1-\ell/2\le-1/3,\qquad
 \|\partial_X H\|\le C.                                               \tag{7}
$$
最后一式可从同一共同度量得出。对单位初态变动，任意 $t\le T$ 的真实流导数范数至多 $C_T$，而 $\|\partial_X\ell\|\le C\sqrt{\ell+\beta}$。在指数期望中求导，以上界 $C_T e^{-2u}\sqrt{u}$ 控制，$u=\int_0^t(\ell+\beta)ds$。固定盒的生成元恒等式也可由 Markov 性对 $S_s\int_0^T S_t1dt$ 在 $s=0$ 求导得到。有限维局部光滑性可直接对有限时长流二次求导，二次变分的源为 $D^2 b(X)$ 乘两条一次变分，在固定盒至多随 $\|X\|$ 线性增长。用有限盒多项式矩和共同度量即可局部交换导数与期望，随后作停时 Itô。没有要求深质量区的平稳谱隙。

## 4. 真实热噪声与标量反馈同时入账

令 $v$ 为适应有限变差过程，$dv=(f_t(v)-u_t)dt$，$x_t=q_t-v_t$。先对有足够矩的输入证明。由 (1)，
$$
 dx_t=(-\lambda_t(v_t)x_t+u_t)dt+\sqrt{2D}\,dW_{0,t}.
$$
对 $H(X_t)x_t^2$ 用原 Itô 公式，漂移为
$$
 x_t^2(\mathcal L-2\lambda_t(v_t))H+2H x_tu_t+2D H
        +4D x_t\partial_q H .
$$
最后一项来自权与误差完全共用的零模噪声。由 (7) 及 Young 不等式，上式至多
$$
 -x_t^2/4+2H x_tu_t+C D .                                            \tag{8}
$$
取 $u=0$，用 $H$ 的上下界，Grönwall 给 (2)。有限窗口中 $v$ 的矩有限，因为 $v f_t(v)\le C(1+v^2+F_t^2)$，而原有限盒有全部所需平稳矩。以 0 为初值时用一致的 $E_\mu q^2\le C$ 即可。由于 $\widehat q$ 只依赖上述两个标量历史，对该历史条件化的真实零模平均条件方差至多为 (2) 右边。

再取 $v\equiv b=E_\nu q$，$u_t=f_t(b)$。平稳平均 (8) 得
$$
 2 E_\mu H(q-b)\big(F-b A/6\big)\ge E_\mu(q-b)^2/4-C D,
$$
因 $E_\mu H(q-b)=0$ 消掉了所有常数。由 $H$ 上下有界得到 (3)。在 $\nu$ 下用 Cauchy 及 Young，利用两测度下方差均为与常数的最小平方距离且测度密度双向有界，得到 (4)。

**边界。** 割线收缩比较的是一条真实零模和一条读取**同一真实非零模历史**的标量轨道。若改变整个初态，非零模历史一般也会改变。本证明没有把这个差异丢掉来断言全场收缩。剩余的物理问题是这些非零模能否以足够强度持续产生 (3) 所需的正向反馈。现有估计未给出 (4) 右边的体积一致上界，因此不能据此宣布移动临界点不存在。
