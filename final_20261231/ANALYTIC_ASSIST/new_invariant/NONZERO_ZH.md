# 从非零模观测中保留和丢失的零模热噪声均有固定份额

原 M1，三维尖球、固定驱动 $a=.18\sqrt3$、零外场、$0\le\beta\le.234$。$q=\int X$，$\psi=X-q$，$D=R^{-3}=1/V$，$B$ 是原零模 Brownian 驱动。令 $\mathcal P_{s,t}=\sigma(\psi_u:s\le u\le t)$。这里考察理想连续非零模观测，未使用相机或改变轨道。

**主结论。** 存在与体积和质量无关的 $c,C>0$。任取 $R\to\infty$，$T\to\infty$，$T=o(V^2)$。对充分大的盒，若
$$
 N_T=(B_T-B_0)/\sqrt T,\qquad L=C\log V ,
$$
则有
$$
 \boxed{\quad
 c\le E|E[N_T\mid\mathcal P_{-L,T}]|^2
 \le E|E[N_T\mid\mathcal P_{-\infty,\infty}]|^2\le1-c .
 \quad}                                                              \tag{1}
$$
因此原均匀外场在此时间尺度上对非零模历史的真实得分既不完全消失，也无法被无误差读取。两端对任意有界的 $T/\chi$ 和 $T\to\infty$ 同样适用，因 $E q^2\le C$ 给 $\chi\le CV$。下界使用两个同步通道，精确扣除线性和二次反馈。上界从原全驱动的分部得到，对任意确定性时间核也成立。

## 1. 只用真实非零模的快速重建

$H$ 是原保留球内去零模的投影，$S$ 是 [.55 到 .65 的热频带](THERMAL_GRAM_ZH.md)，$W$ 是全部非零模的真实 Brownian 驱动。给定 $\psi$ 后，两个漂移写为
$$
 \begin{aligned}
 h(v)&=F+(\beta-A/6)v-v^3/18,\quad
     A=\|\psi\|^2,\quad F=a\|\nabla\psi\|^2-\int\psi^3/18,\\
 g(v)&=g(0)-v\,H\psi^2/6-v^2\psi/6,\quad
 g(0)=(-9K+\beta)\psi-H\psi^3/18+aH|\nabla\psi|^2 .
 \end{aligned}
$$
真实的 $dq=h(q)dt+\sqrt{2D}\,dB$，$d\psi=g(q)dt+\sqrt{2D}\,dW$。省略下标时各系数均用同时刻真实 $\psi$。以 $J_t$ 表示 [Gram 下界](THERMAL_GRAM_ZH.md)式 (1) 的良好事件指示量，有 $E(1-J_t)\le e^{-c_1V}$。令 $b_t$ 为 $\{S\psi^2,S\psi\}$ 张成空间中满足
$$
 \langle b_t,H\psi^2\rangle=-6,\qquad \langle b_t,\psi\rangle=0
$$
的解，$J_t=0$ 时直接置零。其范数一致有界。因原过程连续，$b$ 可预测，用原路径的非零模定义标量估计 $p$，
$$
 dp=h(p)dt+\langle b_t,d\psi-g(p)dt\rangle,\qquad p_{-L}=0 .             \tag{2}
$$
这里是 Itô 积分。该积分可由非零模的历史构造。具体地，$\int b\cdot d\psi$ 由低信息的简单可预测积分逼近，按原稳态的时空二范数取有界的逼近序列即可，漂移误差由 Cauchy 控制。剩余部分是有连续加性输入的标量方程，$b\cdot g(p)$ 至多一次，三次项给不爆炸和唯一性。

记 $\delta=q-p$，$m_p=A/6+p^2/6-\beta$。关键是
$$
 \begin{aligned}
 \langle b_t,g(q)-g(p)\rangle &=J_t\,\delta,\\
 d\delta&=-(\lambda+J_t)\delta\,dt+\sqrt{2D}(dB-\langle b_t,dW\rangle),\\
 \lambda&=A/6-\beta+(q^2+qp+p^2)/18
        \ \ge\ -\beta+\delta^2/72 .
 \end{aligned}                                                       \tag{3}
$$
非零模上的小部分观测反馈在良好事件内多产生 1 的阻尼。这里没有将任何噪声从给定路径中重新抽样。

对每个固定正整数 $j$ 有
$$
 E|\delta_t|^{2j}\le C_j\{e^{-c_j(t+L)}+D^j\},\quad t\ge-L .           \tag{4}
$$
确实，由 (3) 和 Itô，若只用 $\lambda\ge-\beta+\delta^2/72$，漂移的最高次项为负，扩散系数平方至多 $CD$，由此先得到 $\sup_{t\ge-L} E|\delta_t|^{4j}\le C_j$。初态用平稳 $q$ 的各阶矩。然后回到 (3) 保留 $J_t$，
$$
 (E|\delta_t|^{2j})'\le -2j(1-\beta) E|\delta_t|^{2j}
       +C_jD E|\delta_t|^{2j-2}+2j E[(1-J_t)|\delta_t|^{2j}] .
$$
最后一项由 Cauchy 至多 $C_j e^{-c_1V/2}$。吸收低次项即得 (4)。这些 Itô 估计均可按出球停止后作指数积分因子估计再释放。对下文所需的有限组矩，$L=C\log V$ 取足够大即可使 $t\ge0$ 后右边为 $O_j(D^j)$。特别地，$\chi\to\infty$ 时非零模估计的均方误差相对于真实静态零模方差是 $O(1/\chi)$。

## 2. 第二条通道去除二次反馈

在同一二维空间，$J_t=1$ 时取 $v_t$ 满足
$$
 \langle v_t,H\psi^2\rangle=6\beta-A+p^2,\qquad
 \langle v_t,\psi\rangle=-p ,
$$
否则置零。于是 $\|v_t\|\le C(1+A+p^2)$，且逐路径有
$$
 \langle v_t,g(q)-g(p)\rangle=J_t(m_p\delta+p\delta^2/6).
$$
将它与 (2) 和真实零模方程合并，得到
$$
 \boxed{\begin{aligned}
 \langle v_t+b_t,d\psi-g(p)dt\rangle
 &=\sqrt{2D}(dB+\langle v_t,dW\rangle)-d\delta\\
 &\quad-\{\delta^3/18+(1-J_t)(m_p\delta+p\delta^2/6)\}dt .
 \end{aligned}}                                                      \tag{5}
$$
左边完全由 $\psi$ 历史得出，分部中的主动项和全部非线性项使用同一路径。$v$ 的可测积分可先截断再按 (4) 和原场矩界逼近。$\delta^2$ 项若未通过第二条通道去除，只能由该估计覆盖 $T=o(V)$。

令 $f$ 为支撑在 $[0,T]$、二范数为 1 的确定性有界变差时间核，$\operatorname{TV}(f)$ 在零延拓后计算，包含两端跳跃。令 $Z_f$ 为 (5) 左边乘 $f/\sqrt{2D}$ 后的积分，$B_f=\int f\,dB$。则
$$
 \left\|Z_f-B_f-\int f\langle v_t,dW\rangle\right\|_{L^2}
 \le C\{\operatorname{TV}(f)+D\|f\|_1\}.                             \tag{6}
$$
第一项由 (4) 及 $\int f d\delta=-\int\delta\,df$。第二项用 $\|\delta^3\|_2\le C D^{3/2}$ 及异常项的指数小二范数，后者由平稳矩、(4) 及 Hölder 得到。

取 $f=T^{-1/2}1_{[0,T]}$，误差为 $O(T^{-1/2}+D\sqrt T)=o(1)$。由于 $B,W$ 的交二次变差为零，$E[Z_f B_f]=1+o(1)$，同时 $E|Z_f|^2\le C$。这只用正交性，无需假定 $v_t$ 与 $B$ 独立。$Z_f$ 可由 $\mathcal P_{-L,T}$ 恢复，对条件期望用 Cauchy 即得 (1) 左端。一般 $\operatorname{TV}(f)+D\|f\|_1=o(1)$ 时也有同一下界。

## 3. 即使观察全部过去和未来也会丢失固定份额

对任意 $\phi\in C_c^\infty(\mathbb R)$，在全状态作纯零模位移 $d_t=\phi_t e_0$。$e_0=1$ 为常量方向。以 $b_{\rm full}$ 表示原全漂移。令
$$
 M_\phi=\int(\dot\phi_t e_0-\phi_t\,Db_{\rm full}(X_t)e_0)
                         \cdot d(B,W)_t.
$$
由[低得分分部](LOW_SCORE_ZH.md)式 (4) 交换观测和隐藏空间，$E[M_\phi\mid\mathcal P_{-\infty,\infty}]=0$。对任意有限段柱测试，从测试和位移的共同最早时刻以前开始分部，再作稠密逼近即可。因 $Db_{\rm full} e_0=\beta e_0-P X^2/6$，
$$
 E M_\phi^2\le C\|\phi\|_{H^1}^2,\qquad
 E[B_f M_\phi]=\int f(s)(\dot\phi_s+\bar m\phi_s)ds,\qquad
 \bar m=E\|X\|^2/6-\beta .
$$
这里使用[热能下界](../fixed_bias/ENERGY_ZH.md)给出的 $\bar m\ge c_2>0$，四次矩界同[真实滤波](FILTER_ZH.md)。因此
$$
 E\operatorname{Var}(B_f\mid\mathcal P_{-\infty,\infty})
 \ge C^{-1}\sup_{\phi\ne0}
        \frac{|\int f(\dot\phi+\bar m\phi)|^2}{\|\phi\|_{H^1}^2}
 = C^{-1}\int\frac{\omega^2+\bar m^2}{1+\omega^2}
                    |\widehat f(\omega)|^2\frac{d\omega}{2\pi}
 \ge c_3\|f\|_2^2 .
$$
由全方差即得 (1) 右端。

## 4. 与静态问题的距离

这里得到两个不同的结论。零模若有大于直接热尺度的静态起伏，可由非零模记录以消失的相对均方误差恢复。同时在任意趋长但 $o(V^2)$ 的窗口内，给定所有非零模仍不会把原零模热驱动完全过滤掉。前者允许集体慢运动，后者控制外场得分。这些结论还没有界住非零模本身对温度噪声和主动项的联合放大，也未将有限窗口下界交换到每盒先取无限时的静态顺序。
