# 从当前非零模单帧计算的零模估计量

取[第二深点的有限时间割线](LINEAR_ZH.md)的记号，仍只删零模。
在两个深点 $\beta=.15625,.234$，存在固定有限的物理时刻集
$\mathcal T\subset(0,1]$、充分长但固定的 $T$，
以及只使用当前非零模 $Y$、原模型参数和原转移半群的 Borel 函数
$\widehat q(Y)$，使得对所有 $r\ge0$，
$$
 \Pr_\mu\{|q-\widehat q(Y)|>C F(X)+r\}
              \le C e^{-c V r^2},
 \qquad
 F(z)=\max\left\{\max_{t\in\mathcal T}|P_t q(z)-q(z)|,
  \left|\frac1T\int_0^T P_t q(z)dt-q(z)\right|\right\}.              \tag{1}
$$
$F$ 是构造估计量的确定函数。式中 $F(X)$ 只出现在误差界中，
计算估计量时仅需代入候选初值 $Y+u$，无需知道实际零模或观测任何未来帧。

**构造。** 取固定充分大的 $K$，以及充分小而固定的 $\gamma>0$。
在紧区间 $[0,K]$ 上取
$$
       \widehat q(Y)=\max\operatorname*{argmin}_{0\le u\le K}
                                   \{ F(Y+u)-\gamma u\}.
$$
$F$ 连续，故最大极小点存在且可测。例如对每个 $b\in[0,K]$，
事件 $\widehat q\ge b$ 等价于在 $[b,K]$ 与在全区间的最小值相同。
原半群在候选全场上运行，保持原反馈与噪声。

**证明。** 令 $b=.02$ 对应 $.234$，$b=.40$ 对应 $.15625$。
按 [LINEAR_ZH.md 第 5 节](LINEAR_ZH.md)，对 $0<\delta\le K$ 有
$$
 \Pr_\mu\{q\ge b,\quad F(X)+F(X+\delta)<a_*\delta\}
    \le C e^{-c V\delta^2}                                         \tag{2}
$$
其中 $a_*>0$ 固定。在 $.15625$ 处也可直接使用同一论证的一阶部分。
确实对任意确定初态的准备末态 $X$，若 $E q<.398$，则
$q\ge .40$ 的概率指数小。其余初态由[单帧热幅](../phases/FRAME_ZH.md)
在充分长准备后的 $E A>.798$ 和
$(.798+.398^2)/6-.15625>.003$ 得 $E\lambda>.003$，因为 $\delta>0$。
因此 [LINEAR_ZH.md 式 (8)](LINEAR_ZH.md) 的一阶项已给固定正余量，
按其第 5 节从准备热浴浓缩转到 (2)。在这一步不需二阶项的正号。

$F$ 在场的空间二范数上有体积一致 Lipschitz 常数 $C_*$。
取 $C_*\rho<a_*/2$ 的固定 $\rho>0$，令 $\delta_j=K(1+\rho)^{-j}$。
若 $q\ge b$ 且 (2) 在 $\delta_j$ 的坏事件未发生，则对
$\delta\in(\delta_{j+1},\delta_j]$ 同时有
$F(X)+F(X+\delta)\ge a_*\delta/2$。

先设 $b\le q\le K$。若估计值偏低，由极小性立得
$\gamma(q-\widehat q)\le F(X)$。
若偏高，令 $\delta=\widehat q-q$，则
$F(X+\delta)\le F(X)+\gamma\delta$。
故选 $\gamma<a_*/4$，除上述网格坏事件外必有
$\delta\le 8F(X)/a_*$。这解释了目标中的线性项为何取负号。
对超出 $C F(X)+r$ 的事件只需合并 $\delta_j>r$ 的坏事件。
当 $V r^2\ge1$ 时几何求和给 $Ce^{-c' V r^2}$，其余用概率至多 1。

若 $q<b$，由[真正偏置下界](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)
有 $F(X)\ge b+\epsilon-q$，其中 $\epsilon>0$ 固定，
故此处误差直接被 $C F(X)$ 控制。若 $q>K$，
因 $0\le\widehat q\le K$，误差超过 $r$ 要求
$q>\max(K,r)$，由 $\int X^4\ge q^4$ 及势能指数尾得到所需上界。
这证完 (1)。

对 (1) 积分，任意固定 $p\ge1$ 都有
$$
 E|q-\widehat q(Y)|^p\le C_p\left(V^{-p/2}
                      +\frac1T\int_0^T E|q_t-q_0|^pdt\right).
$$
这里对 $F$ 的长窗项用 Jensen，有限个短时项用平稳性，
取每个 $t\le1$ 和 $s\in[t,T]$，对
$|q_t-q_0|^p\le2^{p-1}(|q_t-q_s|^p+|q_s-q_0|^p)$ 作时间平均即可。
特别地 $V E|q-\widehat q(Y)|^2\le C U_T$。
本估计量只作为理论构造，计算 $P_t$ 的代价和数值逼近误差未在此估计。
