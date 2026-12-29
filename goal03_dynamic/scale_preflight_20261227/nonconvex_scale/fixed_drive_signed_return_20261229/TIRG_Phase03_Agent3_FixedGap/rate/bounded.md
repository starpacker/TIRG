# 连续检测的非负检验只需看到目标时间

**结论。** 给出五帧方向二矩的上端以后，长片有没有更快的信息积累途径，可以只检查相邻两段之间新增的一种有界信号。原连续主动稳态 A、B 分别适用。所需最长长度小于目标信息倒数的两倍（目标倒数至少为五帧时）。没有 R 依赖常数，没有长时谱隙，没有求逆小概率转移，也无需将两段当成独立影片。该结果给出检测所需时间的下端，达到指定错误率的上端还需正向证据。

## 1　用实际稳态定义一个有界数

沿用 rate.md。$p_m,q_m$ 是相邻 $m$ 帧正倒密度，$A_m=\int\sqrt{p_m q_m}$，$D_m=1-A_m$。记 $L^{\rm obs}_m(x)=\log(p_m/q_m)(x)$ 为逐样本对数似然比，区别于 $L_m=-\log A_m$。对相邻两个 $m$ 帧块 $x,y$ 取
$$
 r=\frac{p_{2m}(x,y)}{p_m(x)p_m(y)},\qquad
 s=\frac{q_{2m}(x,y)}{q_m(x)q_m(y)},\qquad
 v=\frac{\sqrt r-\sqrt s}{\sqrt r+\sqrt s},\qquad
 Z_m=E_{p_{2m}}[(v_+)^2] .
$$
这里 $v_+=\max(v,0)$。等价地
$$
 v=\tanh\!\left(\frac{L^{\rm obs}_{2m}(x,y)-L^{\rm obs}_m(x)-L^{\rm obs}_m(y)}4\right).
$$
所以 $Z_m$ 只取拼接后对正向证据有增益的一侧，且每部电影贡献在 $[0,1]$ 内。$r=s$ 的强相关不付费。可由 rate.md 第 2 节的两个边界后验和原转移核直接求 $r,s$。对数式用于解释，不声称极小密度比可以从少数样本精确恢复。正性由原非退化高斯读出保证。

**定理。** 下式对任意有正密度的平稳序列及其反序成立，
$$
 \boxed{\quad
 \sqrt{D_{2m}}\le\sqrt{2D_m}+6\sqrt{Z_m},
 \qquad Z_m\le18D_{2m}.
 \quad}                                                        \tag{9}
$$
关键是第一项的常数恰为 $\sqrt2$。若在平方距离递推中把 $2$ 换成更大的固定常数，反复用到检测时间会制造额外幂次。

## 2　证明

以下积分以 $p_m(x)p_m(y)$ 为基准。写
$$
 a=\sqrt{q_m(x)/p_m(x)},\quad b=\sqrt{q_m(y)/p_m(y)},\quad
 R_0=\sqrt r,\quad S_0=\sqrt s,\quad
 f(a,b)=-\tfrac12+a+b-\tfrac14(a^2+b^2),\quad
 g(a,b)=a^2 b^2 f(1/a,1/b).
$$
由边缘一致，$E[R_0^2 f]=2A_m-1$，$E[S_0^2 g]=2A_m-1$。另一方面 $E[abR_0S_0]=A_{2m}$。故
$$
 2(D_{2m}-2D_m)=E[R_0^2 f+S_0^2 g-2abR_0S_0].
$$
恰有 $f+g-2ab=-\tfrac12(1-a)^2(1-b)^2\le0$。在 $R_0\ge S_0$ 处，方括号内的量为
$$
 S_0^2(f+g-2ab)+(R_0^2-S_0^2)\{f-ab(1-v)\}.
$$
令 $d=|1-a|+|1-b|$。逐点 $f\le3/2,\ f-ab\le3d/2$。第二式把 $a=1+x,b=1+y$ 展开即得，$xy$ 为负时其中负因子的绝对值至多一。故 $f-ab(1-v)\le3(d+v)/2$。用 $R_0^2-S_0^2\le4vR_0^2$，该区的贡献上端为
$$
 6E_{p_{2m}}[v_+d+v_+^2]\le6\big(\sqrt{8D_m Z_m}+Z_m\big).
$$
其中 $E_{p_{2m}} d^2\le8D_m$。在 $R_0<S_0$ 处，将 $(x,y)$ 送到 $(\operatorname{rev}y,\operatorname{rev}x)$，积分基准乘上 $a^2b^2$，$R_0,S_0$ 互换，$a,b$ 变成 $1/b,1/a$。故另一区同样受控。相加得
$$
 D_{2m}\le 2D_m+12\sqrt{2D_m Z_m}+6Z_m
 \le(\sqrt{2D_m}+6\sqrt{Z_m})^2.
$$

反向只要用 $|\tanh(a+b)|\le|\tanh a|+|\tanh b|$。令 $w_m=\tanh(L^{\rm obs}_m/2)$，则 $|v|\le |w_{2m}|+|w_m(x)|+|w_m(y)|$。$E_{p_m}w_m^2=H_m\le 2D_m$，由平稳性和边缘化不增 Hellinger 距离即得 $Z_m\le 3(H_{2m}+2H_m)\le18D_{2m}$。

## 3　跨盒验收与有限长度界

给定信息目标 $0<\tau\le1$，记 $m_i=5\cdot2^i$，$k$ 为首个满足 $m_k\ge1/\tau$ 的下标，$V=\sup_{n\ge1}D_n/n$。则
$$
 \boxed{
 \begin{aligned}
 \max\left\{D_5/5,\ \max_{0\le i<k}\frac{Z_{m_i}}{36m_i}\right\}
 &\le V\\
 &\le\max\left\{\tau,\,
 5\left(\sqrt{D_5/5}+3\sqrt2\sum_{i<k}\sqrt{Z_{m_i}/m_i}\right)^2\right\}.
 \end{aligned}}                                                 \tag{10}
$$
第一行来自 (9) 右式。将 (9) 左式除以 $\sqrt{2m}$，沿翻倍长度相加。一般长度向上取最近的 $m_i$，至多损失因子五（五帧以上至多二）。更长的电影由 $D_n\le1$ 直接付清。空和与空最大值均取零。

若 $S\to\infty,\ \tau\ge S^{-O(1)}$，则 $k=O(1+\log S)$，由 (10) 及 $H_5/2\le D_5\le H_5$，
$$
 \sup_{n\ge1}D_n/n\le\tau S^{o(1)}
 \quad\Longleftrightarrow\quad
 H_5\le\tau S^{o(1)},\qquad
 \max_{0\le i<k} Z_{m_i}/m_i\le\tau S^{o(1)}.                     \tag{11}
$$
左侧直接给最优等先验错率 $\eta<1/2$ 的必要时间 $n_\eta\ge(1-2\sqrt{\eta(1-\eta)})/V$，$V=0$ 时按无穷理解。右侧只有非负检验，无高斯矩或跨盒增益假设。可分别代入 $\tau_A=\mathfrak p^2H_B$ 与 $\tau_B=H_B$，但需要另证它们的幂下端。所有读数都在原相机拍出的长片内。没有增设隐藏状态观测或引入额外重启。

(11) 对任意长度的**亲和度亏损**成立，强于仅给某个固定错误门槛的时间下端。要得到每帧 **对数亲和度** 的统一界，请用 rate.md 式 (7) 和更长的体积截断。要排除任意长的检测延迟，可用 rate.md 式 (5) 的有号累积，或前轮 kl/tail.md 末节的双向预测方差界。$Z_m$ 小本身不保证能够快速识别方向。这里未给出原 M1 上的 $Z_m$ 实际临界上端。
