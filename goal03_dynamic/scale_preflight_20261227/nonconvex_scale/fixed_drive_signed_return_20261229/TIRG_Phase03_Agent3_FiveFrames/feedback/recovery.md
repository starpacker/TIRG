# 有号均值、恢复力与隐藏条件方差

使用协作者 [D-B06 第三轮的真实得分恒等式](https://github.com/starpacker/TIRG/blob/082b81ba566886b5daee9e1b5816a83697e78449/reports/TIRG_BOUNTY_D-B06_worker/round3/xi/FEEDBACK_ZH.md)（下称 B06）与 [条件得分分拆](../../TIRG_Phase03_BOUNTIES_20261229/integration/B06_B0_CONDITIONAL_SCORE_SPLIT.md)。零场、固定驱动正臂，$\tau$ 有界。负臂按场反号转移。这里所有不等式使用实际三维场。没有比较高斯近似。

## 1　恢复力的新下界

令 $q=\int\psi,\ m=Eq,\ z=E\int\psi^2,\ \Lambda=\tau+z/6$。每行给出 $\tau\ge-t$ 时的 $\liminf\Lambda>L$。$r$ 是下文平方配平的正参数，和工程裸质量无关。

| $-t$ | $L$ | $r$ |
|---:|---:|---:|
| −.310 | .004 | 3.32 |
| −.300 | .017 | 3.25 |
| −.290 | .030 | 3.19 |
| −.280 | .042 | 3.13 |
| −.250 | .076 | 3.02 |
| −.200 | .125 | 2.94 |
| −.150 | .161 | 3.09 |
| −.100 | .185 | 3.66 |
| −.075 | .196 | 4.18 |
| 0 | .231 | 6.00 |

**证明。** 令 $a_g=.18\sqrt3,\ A=18a_g,\ A_-=5.6118<A<A_+=5.613$，$\delta=1-a_g^2/8$。记 $\langle\cdot\rangle$ 为概率和空间联合平均。按 B06，$g=\langle|D\psi|^2\rangle$，$Y=\langle(\psi^2-z)^2\rangle$，$D$ 为空间缩放梯度。用每个实正交 Fourier 坐标的真实负得分 $f_i$ 和 $I_i=Ef_i^2$ 令
$$
 U=\sum_i e_i f_i/I_i,\quad W=\psi-m-U,\quad
 J=\sum_i1/I_i,\quad d=z-J,\quad g_*=\sum_i h_i/(9I_i),
 \qquad h_i=9|k_i|^2/R^2 .
$$
$W$ 仅在本节表示剩余场，和电影权无关。分部积分给 $\langle U^2\rangle=J,\ \langle W^2\rangle=d-m^2,\ \langle WU\rangle=0,\ \langle(\psi^2-z)U\rangle=2mJ$。故在 B06 式 (4) **先减去 $2mU$，保留同一个 $m$ 进入径向式**，有
$$
 \begin{aligned}
 A g_*&\le A g
 =\langle(\psi^2-z-2mU)W\rangle+2m(9\Lambda-d)\\
 &\le\sqrt{(d-m^2)(Y-4m^2J)}+2m(9\Lambda-d),\\
 \delta Y&\le18n-18\tau z-z^2-(162-A m)g_* .                    \tag{1}
 \end{aligned}
$$
末式沿 B06 式 (5) 配平方前的符号。具体地，$9a_g\langle(\psi^2-z)(-D^2 U)\rangle=A m g_*$，剩下的 $-162(g-g_*)+9a_g\sqrt{Y(g-g_*)}$ 至多为 $a_g^2Y/8$。此处没有给 $m$ 预设正负。

反设子列极限 $\Lambda\le L$。沿用 B06 的径向矩取极限，$n=\lim\#B_R/V\le4.189$，$z\le Z=6(t+L)$，$m^2\le d\le Z$；每行 $162>A_+\sqrt Z$。令
$$
 C=18(4.189)+18t u-u^2,\quad u=\min(9t,Z),\quad
 g_{\max}=\frac{4.189+t^2/(4(1/18-a_g^2/16))}{8}.
$$
后者由主动径向式使用 $\frac12 a_g\sqrt{\langle\psi^4\rangle g}\le g+(a_g^2/16)\langle\psi^4\rangle$。给定 $J\ge j,\ g_*\ge b$，有 $Y\le Y'=(C-(162-A_+\sqrt{Z-j})b)/\delta$。按 B06 方向 Fisher 上界
$$
 I_i/V\le c(h_i;\Lambda,Y,g),\quad
 c(h;l,y,p)=\tfrac12(h+l+\sqrt{(h+l)^2+y/36+4a_g^2 h p/9}).
$$
用 $L,Y',g_{\max}$ 代右端的后三参。从 $j=b=0$ 开始每轮把极限单位球半径分成 4096 段，在 $[a_0,a_1]$ 把 $4(3.14159)(a_1^3-a_0^3)/(3c(9a_1^2;L,Y',g_{\max}))$ 计入新的 $j$，另乘 $a_0^2$ 计入新的 $b$。每轮是重新相加，$Y'$ 由上一轮给出。固定分段后取 Riemann 极限，无须有限盒体积误差假设。迭代七轮。

置 $D_0=Z-j,\ y_0=(C-162b)/\delta,\ k_*=r/2+2j/r$。若 $s=\pm1$ 分别标记 $m\ge0,m\le0$，则 $Y\le y_0+A_s b m/\delta$。当 $m\ge0$ 用 $\Lambda\le L$，当 $m\le0$ 用 $\Lambda\ge-t+(j+d)/6$。由 (1) 对根号作带 $r$ 的算术几何均值，得
$$
 A_- b\le rd/2+y_0/(2r)+m\,x_s(d)-k_*m^2,
\qquad
 x_s(d)=\frac{A_s b}{2r\delta}+
 \begin{cases}
 2(9L-d)&s=+1,\\
 2(1.5j+d/2-9t)&s=-1 .
 \end{cases}
$$
按符号在半轴最大化后，末两项换为 $(s x_s(d))_+^2/(4k_*)$，对 $d$ 凸，检查 $0,D_0$ 即可。[整数开根复算](recovery.py) 逐行验证左端超过两种符号和两个端点的最大值至少 $.001$。极限反设不成立。

## 2　零模隐藏力至少需要多少条件方差

写 $b_0$ 为完整的零模漂移，$f_q$ 为真正的全场零模负得分，$f_m=E[f_q\mid q]$，$I_q=E f_q^2$，$I_m=E f_m^2$。这里按 [历史文 §5](README.md) 的 $F$ 记隐藏力，故 $b_0-E[b_0\mid q]=F-E[F\mid q]$。用真实边缘平稳式 $E[b_0\mid q]=-f_m/V$ 及 $-E[b_0 f_q]=\Lambda$，得
$$
 V E\operatorname{Var}(F\mid q)+I_m/V=V E b_0^2\ge\frac{\Lambda^2}{I_q/V}.
$$
而且不丢掉投影的精确式还给
$$
 (\Lambda-I_m/V)^2\le (I_q/V-I_m/V)\, V E\operatorname{Var}(F\mid q).
$$
这保留了主动电流的全部贡献。

在 $\tau\ge-.25$ 时，按 $\Lambda$ 的子列极限分段。前四段用上一节的 $t=.25$ 和各右端作 $L$，仅计算 $Y'$ 上端和 $c(0;L,Y',g_{\max})$，不用反证。表中最后一列用区间左端平方除以未截位的 $c$ 上端。

| $\Lambda$ | $I_q/V$ 极限上端 | $V E b_0^2$ 极限下端 |
|---:|---:|---:|
| [.076,.077] | .303841 | .019010 |
| [.077,.082] | .308766 | .019202 |
| [.082,.095] | .321365 | .020923 |
| [.095,.140] | .363179 | .024850 |

对 $\Lambda\ge.14$ 的极限，在径向式对 $g$ 和整个主动项配平方，直接得 $Y\le(18(4.189)+81t^2)/\delta$。固定这个上端时 $\Lambda^2/c(0;\Lambda,Y,g_{\max})$ 对正 $\Lambda$ 递增，在 $.14$ 已超过 $.0190$。因此
$$
 \boxed{\liminf V E b_0^2>.0190,\qquad
 I_m=o(V)\ \Longrightarrow\
 \liminf V E\operatorname{Var}(F\mid q)>.0190.}                    \tag{2}
$$
当 $VS\to\infty$ 且标准化得分二矩 $S I_m=O(1)$，第二式的前提成立。没有将此形状条件从长度发散推出。上一份协作计算用 $.050^2/1.32$，此处同时加强了恢复力并保留它与得分上端的相关性。结果见 [逐项核验](recovery.txt)。

## 3　把得分条件从零模转到跨历史均值

取 [增长壳](shell.md) 的任意 $P$，$\mathcal G$ 只含当前时刻及以前的 $(I-P)\psi$ 路径。它包含 $q$。记 $\mathcal P=E[\cdot\mid\mathcal G]$，$h=f_q-f_m$。有以下截去壳后直接可用的估计，
$$
 \begin{aligned}
 B_P&=E\|P(-2a_g D^2\psi-\psi^2/6)\|^2,\qquad
 H_P=V^{-1}E|(I-\mathcal P)h|^2,\\
 V E|(I-\mathcal P)F|^2&\le B_P/\kappa+o(1),\\
 \left|\Lambda-I_m/V+
 E[(\mathcal P F-E[F\mid q])\,\mathcal P h]\right|
 &\le \sqrt{B_P H_P/\kappa}+o(1).                                  \tag{3}
 \end{aligned}
$$
最后一式是条件得分分拆再作一次正交分解。$H_P\le I_q/V=O(1)$。$B_P$ 是同一个高频有号场的能量，包含动能导数与三次力导数的交叉。不能从隐藏维数占比小直接断言它小。$D^2$ 在此表示缩放 Laplacian。

**第二行的证明。** 记 $x=\psi$，$x_*=\mathcal P x$，$e=x-x_*$ 完全在壳上，令 $B=R^{1/4}w^{1/2}$，$d_*=\sqrt{w/R}$，$\ell=\log(eR)$。每一个隐藏坐标用 [增长壳 (2)](shell.md) 后并界得 $\|e\|\le C d_*\ell$，例外超多项式小。故 $\|e\|_4\le C B d_*\ell=O(\ell^{-5})$，而 $x$ 和 $x_*$ 的四范至多为固定常数，允许同样例外。全部例外均可用径向矩和带限的多项式代价去掉。

把 $F$ 在 $x_*$ 处按壳增量展开，一次项方向为 $v=P(-2a_g D^2x_*-x_*^2/6)$，因为 $q$ 保持不动，$F$ 与完整漂移只差 $q$ 函数和常数。在上述球上，$\|v-P\nabla F(x)\|\lesssim\|e\|+\|e\|_4(\|x\|_4+\|x_*\|_4)=o(1)$，故 $E\|v\|^2=B_P+o(1)$。沿半径 $C d_*\ell$ 的整个壳增量球，用同一估计表明泰勒余项是 $O(\ell^{-5})$-Lipschitz。将增量投影回球，$x_*$ 过大时令余项为零，再对该有界 Lipschitz 常数使用增长壳 (2)。去截断后，余项减其条件均值的二范为 $o(V^{-1/2})$。

一次项用 [D-B02 第二轮 §9](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md) 的线性倾斜，代入增长壳 (12)，得到
$$
 E|\langle v,e\rangle|^2\le(1+O(1/\ell))E\|v\|^2/(\kappa V)+O(R^{-\infty}).
$$
具体地，在 $v$ 的单位方向上把标量幅度截到 $R$，以线性倾斜（密度 $1+R^{-2}(X-E_{\mathbb Q}[X\mid\mathcal G])$）作两副本同步耦合。任意低事件上平均端点差的一范记为 $x_1$，二次矩为 $x_2$，取长时平均的极限点。则 $x_1^2\le\mathbb Q(\text{事件})x_2$，且增长壳 (12) 给 $2\kappa(1-O(1/\ell))x_2\le(2/V) R^{-2}x_1/(1-2/R)$ 加可忽略误差。倾斜使 $x_1$ 至少为该事件上辅助条件方差积分乘 $R^{-2}$。停止似然在 $1\pm O(1/R)$ 内，超界及坏集误差即便除以任意固定幂仍可忽略。故对真实条件方差的超界事件本身也适用，再乘回方向长度平方即得。合并泰勒余项完成 (3)。

因此在 $\tau\ge-.25$、$I_m=o(V)$ 下，必有
$$
 \liminf\left\{V E\operatorname{Var}(\mathcal P F\mid q)+B_P/\kappa\right\}>.0190 .
$$
若 $B_P H_P=o(1)$，则不同低历史之间的均值与得分必须满足
$\liminf -E[(\mathcal P F-E[F\mid q])\mathcal P h]>.076$。这个结论要求联合的负号。即便薄壳后验高度集中，也不能把 $\mathcal P F$ 当成只依赖 $q$ 的函数。

## 4　一个和零荷慢谱不同的检验

在 [旧历史与差荷低谱](../critical.md) 的记号下，$f_q=V\mathcal S q$，由分部积分成立。令 $D_{(\epsilon,M]}$ 为同一对称算子的谱投影。取 $R_F=F-E[F\mid q]$。假定 $V E R_F^2$ 一致有界且 $I_m=o(V)$，则
$$
 -\langle R_F,D_{(\epsilon,M]} f_q\rangle
 =\Lambda+O(\sqrt\epsilon+1/\sqrt M)+o(1),\quad 0<\epsilon<M .
$$
确实低谱 $\|D_\epsilon f_q\|_2^2/V\le \epsilon V\mathcal E(q)=\epsilon$。高谱由 B06 式 (2) 的梯度恒等式，
$E\|\nabla f_q\|^2\le V^2 E\|\partial_q b\|^2\le V^2(\Lambda^2+Y/36)$，
故 $\|1_{(M,\infty)}(\mathcal S) f_q\|_2^2/V\lesssim1/M$。两边与 $R_F$ 配对，使用 $E[R_F f_m]=0$。若只看 (3) 的壳内残差 $(I-\mathcal P)F$，同样的两端谱误差由 (3) 自动给出，不需总条件方差假设。这解释了即使 $q$ 的宏观协方差必须由超低谱承担，条件力对得分的配对仍可能由有界的非零谱段承担。
