# 完整电影的上界可以化成局部有符号检验

**结论。** 只要读出含独立非退化高斯噪声，有界标签在电影中的后验二矩就能由分箱二矩从上下两端控制。若二矩有有限幂，噪声白化后各固定阶矩只作次幂变化，还能用最强的一个长方体事件确定幂指数。这个结论不要求某个四点函数代表完整电影。它给出临界问题还需要证明的定向不等式。

## 1　任意隐变量分布的分箱误差

设 $Y=Z+N\in\mathbb R^d$，$N$ 为与 $(Z,s)$ 独立的标准高斯，$|s|\le1$。标签 $s$ 可取播放方向，或对播放方向随机化后的驱动符号。三复模五帧白化后 $d=30$。令 $\phi$ 为标准正态密度，

$$
 m(y)=E\phi(y-Z),\quad D(y)=E[s\phi(y-Z)],\quad
 f=D/\sqrt m,\quad H=\int f^2.
$$

于是 $H=E[E(s\mid Y)^2]$。取边长 $a>0$ 的立方体分割 $\mathcal C$，定义 $m_C=\int_Cm$、$D_C=\int_CD$ 以及 $H_a=\sum_C D_C^2/m_C$。对每个整数 $k\ge1$ 有

$$
 \boxed{0\le H-H_a\le 13 d a^2 k^3 H^{1-1/k}.}\tag{1}
$$

零信号时直接取零。无需隐过程 Markov、存在密度、有矩、微弱驱动或已经到稳态。白化只需按读出噪声的标准差换算坐标。

### 第一步，导数估计

固定坐标 $i$，将 $f(y+t e_i)/\sqrt{m(y)}$ 写作

$$
 \frac{D(y+t e_i)}{m(y)}
 \left(\frac{m(y+t e_i)}{m(y)}\right)^{-1/2}.
$$

两个比值在 $t=0$ 的 $j$ 阶 Taylor 系数分别是给定 $Y=y$ 后 $s(-1)^j\mathrm{He}_j(N_i)/j!$ 和 $(-1)^j\mathrm{He}_j(N_i)/j!$ 的条件均值。第二个比值常数为一。二项展开中 $|\binom{-1/2}{r}|\le1$。总阶 $k$ 的乘积按 $j_0+\cdots+j_r=k$ 计数，$j_0\ge0$，其余为正，共 $2^k$ 项。

若 $j\ge1$，利用独立标准高斯 $G,G'$ 和由生成函数得出的 $\mathrm{He}_j(G)=E[(G+iG')^j\mid G]$，有

$$
 \|\mathrm{He}_j(G)\|_{2k/j}
 \le (2^k k!)^{j/(2k)}\le(2k)^{j/2}.
$$

条件 Jensen 及各因子的 Hölder 指数 $2k/j$ 给

$$
 \|\partial_i^k f\|_{L^2(dy)}
 \le k!\,2^k(2k)^{k/2}.
$$

这里乘回的 $\sqrt m$ 把 Lebesgue 二范精确变成概率律 $m$ 下二范。Fourier 空间对 $|\omega_i|^2|\widehat f|^2$ 插值，得

$$
 \|\nabla f\|_2^2\le 8dk^3 H^{1-1/k}.\tag{2}
$$

### 第二步，控制分母在格内的变化

令 $P$ 是 Lebesgue 二范中逐格常函数投影，$\Pi$ 是逐格投向 $\sqrt m$ 的投影。$\|\Pi f\|_2^2=H_a$。三角不等式给

$$
 \sqrt{H-H_a}\le \|f-Pf\|_2+\|(1-\Pi)Pf\|_2.
$$

立方体的方差不超过边长平方乘平均梯度平方，可沿坐标用一维差分积分、Cauchy 后作方差张量化。第一项由 (2) 控制。第二项在单格的平方为

$$
 |C|\bar f_C^2\frac{\operatorname{Var}_{C}(\sqrt m)}{\bar m_C}
 \le \frac{a^2}{4}\left(\int_C f^2\right)
 E_m[|\nabla\log m|^2\mid C].
$$

横线和方差对格内均匀律。以权 $m_C$ 求和，两因子分别是 $\int_C f^2/m_C\le1$ 及条件得分二矩。前者加权均值为 $H$。由 $\nabla\log m=-E[N\mid Y]$、条件 Jensen 和 $\||N|^2\|_k\le 2dk$，所得第二项平方不超过 $a^2 dk H^{1-1/k}/2$。合并两项，$(\sqrt8+1/\sqrt2)^2=12.5<13$，得到 (1)。

若只算有限个格，遗漏费用至多为遗漏总概率。取 $0<\delta<1$ 和整数 $k$ 使 $13e d a^2 k^3\le\delta$。若 $H\ge e^{-k}$，有 $H_a\ge(1-\delta)H$，否则直接用 $e^{-k}$。故对任意有限子集 $\mathcal T$，

$$
 \sum_{C\in\mathcal T}\frac{D_C^2}{m_C}\le H
 \le \max\left(e^{-k},
 \frac{\sum_{C\in\mathcal T}D_C^2/m_C+P(Y\notin\cup\mathcal T)}{1-\delta}\right).\tag{3}
$$

式 (3) 可以算严格误差。它在三十维的直接枚举极贵。本轮没有用它替换原五帧数值区间。


## 2　以最大有符号矩形替代未知后验

令 $a=(1+\log\xi)^{-2}$，三种标签分别为给定正驱动的 A、B 播放方向和随机播放的 B 驱动符号。在噪声单位下定义

$$
 L_X=\sup_{C\in\mathcal C}\frac{|D_{X,C}|}{\sqrt{m_{X,C}}},\qquad X=A,B,p.
$$

若 $H_X\ge\xi^{-N}$ 对某个有限 $N$ 最终成立，取 $k=\lceil (N+1)\log\xi\rceil$，(1) 给 $H_{X,a}/H_X=1-O(1/\log\xi)$。若对每个固定 $j$ 有 $E|Y|^j\le\xi^{o(1)}$，对任意 $\epsilon>0$，半径 $\xi^\epsilon$ 外取 $j>(N+1)/\epsilon$ 即只损失 $o(H_X)$。与球相交的格数至多 $\xi^{d\epsilon+o(1)}$。因 $\epsilon$ 可任意小且 $L_X^2\le H_X$，有

$$
 H_X=L_X^2\xi^{o(1)},\qquad
 \boxed{\frac{K_*^2}{1+B_*}
 =\left(\frac{L_A}{L_p L_B}\right)^2\xi^{o(1)}.}\tag{4}
$$

这里 $H_p=\mathfrak p^2$。最强格可随尺度移动。没有先固定一条四点响应并默认它饱和。取最大格涉及真实概率，不能把开发数据上选出的样本最大值当作总体下界。三十维的 $\xi^{o(1)}$ 个事件仍可能非常多。

对时间方向，正倒播放两律 $P,Q$ 互为倒序，$w=D/m$，$I=2E_m[w\operatorname{atanh}w]\ge2H$。Jensen 给 $|\operatorname{atanh}w|\le (|y|^2+\max_\pm E|Z_\pm|^2)/2$，其中 $Z_\pm$ 是两律无噪信号。再用 $(1-t)\operatorname{atanh}t\le t$、$0\le t<1$，有 $I\le E_m[w^2(2+|y|^2+\max E|Z_\pm|^2)]$。各阶次幂矩和有限幂下界使 $I=H\xi^{o(1)}$，证明同上按内外球拆分。固定帧距和有限阶矩在单盒成立，跨盒条件尚未验证。

实际上，若只需证明有一个幂下界，任一满足该下界的有符号见证和次幂二矩已经足够。上界也可直接使用 (3)，取任意大的固定 $N$，无需预设正下界。高斯噪声用于控制对任意精细集合的漏失。白化各阶矩次幂用于控制整个电影范围的迭加。

## 3　真正的 MH 与连续过程都适用的有向行列式

用 $C=C_0\times\cdots\times C_4$，定义 $A_j(x)$ 为在状态 $x$ 读到第 $j$ 帧落入 $C_j$ 的条件概率，等于六个一维高斯区间概率的乘积。以下 $A_j$ 表示乘法算子。取原稳态下的一帧转移 $P$，在原离散启动算法的稳态版本里为四次物理步合成。定义 $S=(P+P^\dagger)/2,\ J=(P-P^\dagger)/2$，伴随相对于真实稳态。记

$$
 F(T_1,T_2,T_3,T_4)=
 \langle 1,A_0 T_1 A_1 T_2 A_2 T_3 A_3 T_4 A_4 1\rangle_\mu .
$$

固定驱动时 $m_C,D_C$ 分别为把 $T_j=S+J$ 展开后含偶数和奇数个 $J$ 的有符号和。奇数部分恰有四个一次项、四个三次项。各项可以相消。对 $p$ 则先随驱动符号各取偶数部分，再取两驱动之半差和半和。这里从未假定观测过程是 Markov。非平稳初态仍可直接对原正放与倒序事件概率作差使用 (1)，但不能替换成同一个稳态伴随。

还有一个对任意合法正算子的等价公式。令 $l_i=(P^\dagger A_{i-1})\cdots(P^\dagger A_0)1$，$r_i=(P^\dagger A_{i+1})\cdots(P^\dagger A_4)1$，空积为一。逐边把左段的 $P$ 与右段的 $P^\dagger$ 拼接，得

$$
 D_C=\sum_{i=0}^{3}
 \langle l_i A_i,J A_{i+1} r_{i+1}\rangle_\mu.
$$

每项等于用 $\mu(dx)P(x,dy)$ 对
$[l_i(x)A_i(x)A_{i+1}(y)r_{i+1}(y)-l_i(y)A_i(y)A_{i+1}(x)r_{i+1}(x)]/2$
积分。对角拒绝原子消失，拒绝对多步传播和两侧权重的影响保留。这个公式无需除以隐藏路径的对数平均。

因此，在上述条件下，排除额外幂等价于同时证明所有 A 格的有向和不超过 $\sqrt{m_{A,C}}L_pL_B\,\xi^{o(1)}$，并找到一格达到反向界。若跨尺度已保护主文中的三角响应及 B 的两条测试，只剩统一上包。R3 目前给出一条局部强响应，尚无跨尺度统一上包。
