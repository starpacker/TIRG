# 单独约束真实电流造成的零模时钟缩短

原 M1，沿用[两项损失](TWO_LOSSES_ZH.md)和[严格余量](STRICT_LOSSES_ZH.md)的记号。定义**对称时钟**与真实时钟的两个无量纲比率
$$
 t_s=\frac{V E[f(-L_s)^{-1}f]}{\chi^2},\qquad
 t=\frac{T_q}{\chi},\qquad f=q-E q,\quad\chi=V E f^2 .
$$
这里 $L_s$ 由真实稳态密度确定。$t_s$ 也可只用单时刻的 $V E[f F]/\chi$ 和 $E\|\partial F\|^2$ 作最优平方比求出。$t$ 只需原零模自相关。下文不测外场响应、主动响应、原电流零模或全场得分的时间序列。

**定理。** 在每个固定盒令 $M=\partial(-L_s)^{-1}(f/\chi)$，$J_M(X)=\langle j(X),M(X)\rangle$，则
$$
 \boxed{\qquad t_s-t=V\int_0^\infty E[J_M(X_0)J_M(X_v)]\,dv.\qquad} \tag{1}
$$
这个观测是电流沿对称 Poisson 梯度的投影，一般不同于 $j_0$。

沿 $\chi\to\infty$ 且 $\limsup R_a/\chi\le0$ 的族，**若真实时钟比的上极限不超过左列，则差额的下极限必须严格超过相应右列**。不要求 $t$ 有正下界，不预设 $R_F/\chi$。

| $\limsup t$ 上限 | $\beta=.234$ 的 $\liminf(t_s-t)$ | $\beta=.15625$ 的 $\liminf(t_s-t)$ |
|---:|---:|---:|
| .5 | .5759 | .6609 |
| 1 | .3448 | .4909 |
| 2 | .1237 | .2965 |
| 3 | .0299 | .1826 |

反过来，在任一行的时钟上限下，若差额的上极限不超过对应表格数值，则 $\liminf R_F/\chi>0,\ \liminf R_a/\chi>0$。例如 $T_q/\chi\to1$ 时，只要静态比率 $t_s$ 上极限至多 1.3448 或 1.4909 即可。没有取得原点位的相应上界。

## 1. 真实电流给出两时钟差

令 $x=\partial(-L)^{-1}f/\chi$。对称和真实能量分别为
$$
 \|M\|^2=t_s,\qquad \|x\|^2=(M,x)=t .
$$
又 $x=P M$，$P=(I-\mathcal K)^{-1}$，$\mathcal K$ 是真实电流的反对称算子。因此
$$
 \partial(-L)^{-1} J_M=(P-I)M=x-M .
$$
对真实 Poisson 解取能量即得 (1)。说明固定盒的可积性如下。$F=(-L_s)^{-1}(f/\chi)$ 对应梯度 M 在固定盒有多项式加权平方矩。确实，用光滑正权
$w_n=(1+\|X\|^2)^n$，以 $\min(w_n,L)F$ 测试对称弱式。由 $|\partial w_n|^2/w_n\le C_n w_{n-1}$，
$$
 D E[\min(w_n,L)\|M\|^2]\le
 C D E[w_{n-1} F^2]+ C E[w_n |f F|]/\chi .
$$
$n\ge1$，第二项固定盒有限。先有 $F\in H^1(\mu)$，在该盒内按 [真实尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 式 (11)，对任何 $G\in H^1$ 有 $E\|X\|^6G^2\le C_R E[G^2+\|\partial G\|^2]$。将此式用于 $\min(w_{n-1},L)^{1/2}F$，令 L 增大，即可由较低阶的 F 和 M 加权矩逐阶归纳。故 $J_M\in L^2$，由电流无散度其均值为零。由固定盒谱隙，右侧积分收敛。上述矩只用于定义，常数没有进入下节。

## 2. 联合投影给显式曲线

取 $p=R_F/\sqrt{\chi T_q}$，$w=x/\sqrt t$。于是 $(w,M)=\sqrt t$，$(e,M)=1$，$(e,w)=p$，$e=1$。任取实数 $c\ge0$，平方展开给
$$
 t_s=1+2c(\sqrt t-p)-c^2(1-p^2)
       +\|M-e-c(w-p e)\|^2 .                                    \tag{2}
$$
沿任何 $t\to t_0>0$ 的有界子列，若 $\limsup R_a/\chi\le0$，则由 [CENTERED](../joint_flow/CENTERED_ZH.md) 得 $\limsup p\le b$，其中选取
$$
 (b,k)=
 \begin{cases}
 (.490291,.16722)&\beta=.234,\\
 (.345858,.12765)&\beta=.15625.
 \end{cases}
$$
b 略大于上篇的 $1/\sqrt B$。若有子列 $p\ge b+\epsilon$，将有 $R_F/\chi=p\sqrt t$ 远离零，原有号界即给矛盾。

对 $0\le c\le1/b$，(2) 的前三项在 $p\le b$ 时以 $p=b$ 最小。用同一真实漂移 $H=\partial b_0$ 测试剩余的平方，由[严格余量](STRICT_LOSSES_ZH.md)第 2 节，
$$
 \begin{split}
 (M,H)=-1/\chi,\quad (e,H)=-m,\quad
 (w,H)\le l_\beta+o(1),\quad
 \|H\|\le U(m),\qquad m\ge m_0=1.04/6 .
 \end{split}
$$
这里仅需 $\|u\|\to\infty$，由 $t_0>0$ 保证。因 $U(m)/m$ 递减，$m_0/U(m_0)>.1642$，有
$$
 \liminf\|M-e-c(w-p e)\|^2\ge (.1642-c k)_+^2 ,
$$
其中 $k\ge .1642(b+l_\beta/m_0)$。令
$$
 D_b(y)=\max_{0\le c\le1/b}
 \left[1-y^2+2c(y-b)-c^2(1-b^2)+(.1642-ck)_+^2\right].
$$
则
$$
 \boxed{\quad \liminf(t_s-t)\ge D_b(\sqrt{t_0}) .\quad}         \tag{3}
$$
对 $t_0=0$，即使没有 p 的界，此式仍成立。确实此时右端最大值在 $c=0$，仅需用 $(M,H)=-1/\chi$、$(e,H)=-m$、$(M,e)=1$。

对 $0\le y\le1/b$，$D_b$ 非增。括号中关于 c 严格凹，因 $1-b^2-k^2>0$。在 $c=y$ 处 c 导数至多 $2b(by-1)\le0$，故唯一最大点 $c(y)\le y$。最大点由紧性和唯一性连续依赖 y，用相邻最大点夹住差商，得 $D_b'(y)=2c(y)-2y\le0$。这证明只需用表中上限代入，不必先知道 t 收敛。若丢弃最后一个平方且 $b^2\le t_0\le b^{-2}$，(3) 仍给 $(1-b\sqrt{t_0})^2/(1-b^2)$。

开头表后的充分结论也可直接看出。若差额上限满足表格，则不允许有 $t\to0$ 的子列，也不允许任何子列上 $\limsup p\le b$，因为上面证明只用了这个 p 条件。故 $\liminf p>b$ 且 $\liminf t>0$，再用原有号定理即可。

**检查。** [check_filtered_current.py](check_filtered_current.py) 用有理试探 c 核算每个余量，包含正部折点两侧。无新物理积分或确认集访问。
