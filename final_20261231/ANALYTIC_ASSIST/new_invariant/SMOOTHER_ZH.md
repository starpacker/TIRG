# 条件化后真实隐藏响应的精确收缩恒等式

**结论。** 原 M1 可以只观察零模，也可观察任意固定正交低坐标组。隐藏部分可包含其余全部软模。给定完整起点和未来整段真实低记录，考察隐藏初值对低漂移条件期望的响应。它在每个 $\Re z>0$ 上的均方传递范数至多 1，常数与盒长、质量、观测秩和 $\Re z$ 无关。这个结果既不要求隐藏切向稳定，也不以独立噪声重抽来代替给定低历史。以下给出精确等式，保留与原低噪声的联合抵消。主线 R150 的固定高带可用，但没有下限为 $1/4$ 的限制。

记号见[真实滤波](FILTER_ZH.md)。$Y=P_LX,\ Z=P_H X$，$h=P_Lb$，$B,W$ 是真实低、高 Brownian 驱动。$H$ 在此只表示隐藏的正交余空间。$D=1/V$。全历史条件化的记号为
$$
 \mathcal C_t=\sigma(X_0,Y_{[0,t]}),\qquad
 \mathcal C_\infty=\sigma(X_0,Y_{[0,\infty)}).
$$
初值微分 $\partial_H^0$ 只变化 $Z_0$，保持已观察的整条低路径不变，包含由此产生的后验权变化。它不同于沿某个固定高噪声样本的切向导数。

## 1. 复频率的精确分配

对 $\Re z=\sigma>0$ 及低常向量 $a$（本文 $a$ 仅在测试中作方向，不改模型），令
$$
 F_t=\int_0^t e^{-zr}a^\top h(X_r)\,dr,\qquad
 N_t=\int_0^t e^{-zr}a^\top dB_r,\qquad
 A_t=\partial_H^0 E[F_t\mid\mathcal C_t].
$$
实、虚部分开做分部，二矩采用模方。$F_\infty,N_\infty$ 在每个有限盒的任意有限阶矩下存在。下面证明 $A_t\to A_\infty$ 于二范数，极限为 $\partial_H^0 E[F_\infty\mid\mathcal C_\infty]$ 的弱导数。原模型的恒等式为
$$
 \boxed{\quad
 E\|A_\infty\|^2+
 2\sigma E|E[N_\infty\mid\mathcal C_\infty]|^2=\|a\|^2 .
 \quad}                                                              \tag{1}
$$
因此一切 $\Re z>0$ 及体积变化下，**经过低轨条件化的隐藏反馈不能单独形成发散的均方传递**。$z\downarrow0$ 时仅由此不保证第二项有统一正下界，也未声称两个分量都收敛到边界值。

## 2. 新的条件方差表示

给定 $T$，在时间 $s$ 揭示 $\mathcal G_s^T=\sigma(X_0,Y_{[0,T]},W_{[0,s]})$。对终态光滑实函数 $g$（含多项式），有
$$
 E\operatorname{Var}(g(X_T)\mid\mathcal C_T)
  =2D\int_0^T E\left\|\partial_H^0 E[g(X_t)\mid\mathcal C_t]\right\|^2dt .    \tag{2}
$$
这个被积量含给定整个长度 $t$ 低记录的预测响应。对上述 $F_T$ 则有
$$
 E\operatorname{Var}(N_T\mid\mathcal C_T)
 =\frac1{2D} E\operatorname{Var}(F_T\mid\mathcal C_T)
 =\int_0^T e^{-2\sigma s}E\|A_{T-s}\|^2ds .                            \tag{3}
$$
第一个等号用 $F_T+\sqrt{2D}N_T=\int_0^T e^{-zr}a^\top dY_r$ 已知。这里对复变量的条件方差均指中心化后的模方条件期望。

为证明 (2)–(3)，固定盒、固定 $T$ 时 [高 Brownian 得分](FILTER_ZH.md) 第 2–3 节仍可用。普通高变分界此时只需 $\|J_{s,u}\|\le .85^{-1/2}e^{\beta(s-u)}$，由共同度量限制到任一保留子空间给出。取 Fourier 模切分时高低投影与度量可交换。若换一般正交坐标组，则在每个固定盒使用欧氏单边 Lipschitz 常数 $L_R$ 即可，见[有限盒证明](../moving_static/CONTINUE_ZH.md)第 2 节。这里的非一致常数仅用于有限时分部，不进入 (1)。

令 $S_s^T$ 为参考高噪声的对数似然导数，
$$
 S_s^T=\int_s^T(C_r J_{r,s})^\top dB_r,\qquad
 C_r=P_L Db(X_r)P_H.
$$
记 $\bar S_s^T=E[S_s^T\mid\mathcal G_s^T]$。在 $\mathcal G_s^T$ 中 $W_s-\int_0^s\bar S_r^Tdr$ 是 Brownian 运动且有鞅表示性质。后者因初始时给出 $X_0,Y_{[0,T]}$ 后条件律与参考 Wiener 律等价，由密度鞅换测度得到。对 $U=g(X_T)$ 或 $F_T$，揭示过程 $E[U\mid\mathcal G_s^T]$ 的鞅系数为
$$
 E[\delta_s^W U\mid\mathcal G_s^T]
   +\operatorname{Cov}(U,S_s^T\mid\mathcal G_s^T).                      \tag{4}
$$
$\delta_s^W$ 指固定低记录时对高驱动的 Wiener 导数。确实，对简单 $\mathcal G_s^T$ 可预测测试过程，先对参考 Wiener 律下的 $U$ 乘似然作分部，得到 $\delta_s^W U+U S_s^T$。再减去 $\bar S_s^T$ 的漂移，即得 (4)。有限盒上的多项式矩、流导数界和得分鞅矩允许平方可积逼近。上述条件协方差只对实向量 $S_s^T$ 展开，无额外共轭号。

固定过去至 $s$，按 Markov 性，未来在给定 $X_s,Y_{[s,T]}$ 后取条件期望。将 $Z_s$ 沿单位方向 $d$ 变化，给定低记录的高轨导数为 $J_{r,s}d$，对数似然导数为 $d^\top S_s^T/\sqrt{2D}$。因此 (4) 正好是 $\sqrt{2D}$ 乘条件期望对 $Z_s$ 的导数。$U=F_T$ 时，时刻 $s$ 前的积分已揭示，未来部分还带 $e^{-zs}$ 的系数。由条件鞅等距及平稳性就得到 (2)、(3)。

## 3. 一段固定的初始变动给出无限未来的导数

不能直接令 $T\to\infty$ 后继续用可能增长的 $J_{T,0}$。下面将完整导数改写为只用最初 1 个物理时间单位的测试。取隐藏方向 $d$，$\eta_s=(1-s)_+d$，不含低分量，记
$$
 M_d=(2D)^{-1/2}\int_0^1[\dot\eta_s-Db(X_s)\eta_s]\cdot d(B,W)_s .
$$
对 $T\ge1$，
$$
 \boxed{\qquad
 d^\top A_T=E\left[\int_0^1 e^{-zs}a^\top C_s\eta_s ds
                         \ \middle|\ \mathcal C_T\right]
       -\operatorname{Cov}(F_T,M_d\mid\mathcal C_T).
 \qquad}                                                           \tag{5}
$$
特别注意后验变动项的负号。推导可以不用对起点给定低记录的条件密度作形式求导。对有界光滑低记录测试 $\xi$，考虑保持 $Y$ 逐点不变、高路径沿 $\eta_s$ 移动的变分。这同时移动起点 $Z_0$，并把全 Brownian 运动沿适应控制 $(\dot\eta-Db\,\eta)/\sqrt{2D}$ 微分。两者相加对全状态路径的导数恰为 $\eta_s$。故在给定 $X_0$ 的原转移期望中
$$
 \partial_{Z_0,d} E_{X_0}[F_T\xi]
    =E_{X_0}[\xi(\delta_\eta F_T-F_T M_d)] .
$$
此处初态微分左侧含实际低路径的变化，右侧不再含低路径测试的导数。对 $F_T=1$ 有相同结论。因此在给定 $Y$ 的归一化条件期望上按商法则得到 (5)。选 $\eta_s=J_{s,0}d$ 时，$M_d$ 改为在 $[0,T]$ 上定义且等于 $-d^\top S_0^T/\sqrt{2D}$，同一分部也给出第 2 节所用的正号条件得分公式。

严格地，有限 $T$ 可取低参考 Brownian 路径和 $Z_0$ 的 Lebesgue 测度为共同参考。上述分部对紧支的初态测试也成立，给出了分子、分母沿直线的弱一阶导数。分母在几乎每条条件直线的紧段可取严格正的下界。一个验证是把低参考路径的 Girsanov 指数先对参考高噪声作 Jensen。所得下界是参考对数似然均值的指数。参考高解和初值导数在初值紧段上有有限积分二矩，沿单初值坐标作微分及随机 Fubini，得到该均值的局部绝对连续版本，故下界在紧段严格正。这里先对其他初值及参考路径取几乎处处，再用一维商法则。起点移动引起的高初值方向导数和低参考坐标之间没有交叉项。

现在 (5) 右侧在 $T\to\infty$ 下强二范数收敛。用 $F_T\to F_\infty$ 于四范数，$M_d$ 的四矩有限，以及条件期望的鞅收敛即可。有限维中所有基方向均如此，故 $A_T\to A_\infty$。若需直接定义无限历史下的弱导数，在给定 $\mathcal C_\infty$ 的试探空间用
$$
 E[\partial^0_d U\cdot \xi]
 =E\!\left[U\left\{(M_d-\partial_d\log\mu(X_0))\xi-\partial^0_d\xi\right\}\right]
$$
刻画，$\xi$ 为起点紧支的光滑低路径柱函数。此分部来自对联合初始密度和上式低路径转移同时求导。有限 $T$ 时按 (5) 验证，强收敛给无限时公式。这里 $\partial_d\log\mu$ 仅在固定盒紧集上使用。

令 $T\to\infty$ 于 (3)。右边取极限时可由 (5) 得到 $T-s\ge1$ 上的固定盒共同二矩上界，$T-s<1$ 的积分由 (3) 在 $T=1$ 时的有限性乘一个指数衰减因子控制。于是极限为 $E\|A_\infty\|^2/(2\sigma)$。$N_T$ 的投影和自身均在二范数中收敛，$E|N_\infty|^2=\|a\|^2/(2\sigma)$，即得 (1)。

## 4. 物理含义

分开估计 $J_{r,0}$ 及对数似然项时，若仅观察零模，未观察的第一壳也可能带来发散记忆。式 (1) 直接控制两者的真实条件组合，适用于任意一列趋于零的正实频率和任意趋近虚轴的阻尼。被控制量是给定低轨道后的隐藏初值响应，不能代替改变低轨道本身时的反馈导数。若低噪声平移得分趋零，则第一项必须饱和到 $\|a\|^2$。尚未排除这种饱和，亦未从该式推出实际稳态易感度上界。
