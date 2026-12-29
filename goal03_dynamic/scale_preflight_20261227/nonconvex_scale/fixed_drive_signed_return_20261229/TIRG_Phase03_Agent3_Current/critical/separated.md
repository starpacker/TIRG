# 两部电影标记的完整中心创新费用

同一真实符号臂，标记可以任意相关。两者分别出现在原乘积公式的两条臂上。下文沿用 gain.md 的质量、壳、停止与快核条件，$k=e^{\kappa t}$。$U,W$ 为两部真实电影的有界标记，联合读出噪声可按实际实验处理，$|U|,|W|\le1$，$\|U\|_{L^2}\le p,\ \|W\|_{L^2}\le J$。$u_t=E[U\mid\mathcal L_t]$，$Q_t=E[W\mid\mathcal F_t]$，$\bar Q_t=\pi Q_t$，$du=G_U\cdot dI/\sqrt2$，$d\bar Q=G_Q\cdot dI/\sqrt2$。全历史中若有独立观测噪声，可先对单个标记积分，再取其全历史物理鞅。选定一个确定性对称压缩 $M$，置
$$
 R_m=\xi^TM\xi,\qquad K=\operatorname{Cov}_\pi(H,Q),\qquad
 C_c=\operatorname{Cov}_\pi(R_m,Q).
$$
记 $K,C_c$ 的低创新系数分别为 $H_K/\sqrt2,H_c/\sqrt2$。后者包括中心 $m$ 自身的创新。以下矩阵范数默认为 Hilbert–Schmidt。

**新结果。** 对常数 $C,c>0$，令 $\epsilon_R=Ce^{-cR^2}$，则
$$
 E\int k\,\|H_K\|^2\le CJ^2+\epsilon_R,\qquad
 E\int k\,|H_c|^2\le CJ^2\log(eR)+\epsilon_R .                 \tag{15}
$$
因此原中心协方差乘以低历史标记时，三个创新贡献满足
$$
 \boxed{
 E\int k\left[|u|\,|a_M|\,|G_Q|
     +|u|\,\|G\|\,\|H_K\|+|G_U|\,|H_c|\right]dt
 \le CpJ\sqrt{\log(eR)}+\epsilon_R .}                            \tag{16}
$$
式中取绝对值，不依赖与平均方向的有号抵消。没有把 $u_t Q_t$ 当作鞅。对中心物理二次量 $R_m/R$，对应三项整体再除 $R$。若 $p=p_B,J=J_B$ 只在混合律下定义，须按真实符号臂的混合支配换入常数。另一种从同一电影乘积出发的估计见 mixed.md。

## 1. 同一停止时刻保证全部有界倾斜的中心矩

先对 $0\le W\le1$ 证明，取
$$
 \eta=e^{-R^2},\qquad w=(W+\eta)/(1+\eta),\quad
 q=E w,\qquad \widetilde P=wP/q.
$$
这一正则化只是证明用的权。下文先对 $w$ 计算，并暂用 $Q,\bar Q$ 表示它的全、低历史鞅。令 $z=\bar Q$。$\tilde\pi$ 为倾斜后的低历史条件律。由 $\tilde\pi(dH)/\pi(dH)\le1/z\le2e^{R^2}$ 及 gain.md 以 $p_*=2\lceil R^2\rceil$ 取的同一个原滤波停止时刻 $\sigma$，对 $t<\sigma$，
$$
 (\tilde\pi|H-m|^4)^{1/4}
 \le z^{-1/p_*}(\pi|H-m|^{p_*})^{1/p_*}\le C_w .
$$
这里 $C_w$ 仅依赖固定壳宽及物理常数。因而 $d=\tilde m-m$ 与 $\tilde\pi|H-\tilde m|^4$ 均有固定上界，适用于所有这些路径权。无需预先假定倾斜后的后验满足另一个滤波集中定理。

全状态额外漂移写为 $2v$。由 $Q_t\in[\eta/(1+\eta),1]$，密度鞅的条件熵给任意低历史停止时刻 $\tau$
$$
 \widetilde E_\tau\int_\tau^0 \tilde\pi_t |v_t|^2dt\le R^2+\log 2 .
$$
这是先在全历史上对 $\log(Q_0/Q_\tau)$ 使用倾斜 Itô，再向低历史投影。$\tau\le t$ 是低历史可测。由 $\int k\lesssim R^{-2}$，
$$
 \widetilde E_\tau\int_\tau^0 k(t)(\tilde\pi_t|v_t|^2)^{1/2}dt\le C.
                                                                    \tag{17}
$$

## 2. 倾斜后协方差的整个创新矩阵

令 $\tilde G/\sqrt2,\tilde T_j/\sqrt2$ 分别为倾斜均值、倾斜中心协方差对第 $j$ 路低创新的扩散系数。这里 $\tilde T_j$ 是完整倾斜创新，不能只保留原 $b_L$ 的条件协方差。可通过倾斜分子鞅除以 $z$，或在倾斜下直接投影得到。因换测度等价，低创新只改漂移，扩散系数在同一轨道上相同。$\tilde\xi=H-\tilde m$，则倾斜后 $\tilde C$ 的漂移恰为
$$
 \tilde\pi[\tilde\xi(b_H+2v_H)^T+(b_H+2v_H)\tilde\xi^T]
       +2\mathbf1-\tilde G\tilde G^T/2 .
$$
取迹再用 (2) 和 (17)，如原 $V_2$ 的估计，得到 (18) 第一式。应用 gain.md 的矩阵熵时，将 $D_*$ 中的 $4D_0$ 放宽到能覆盖上面倾斜迹上端的固定常数。额外漂移只增加
$4\tilde\pi\langle f'(\tilde C)\tilde\xi,v_H\rangle$，绝对值至多
$C\log(eR)(\tilde\pi|v|^2)^{1/2}$。由 (17) 可支付。其余部分在 $L+\tilde m$ 展开，(2) 对所有这样的场成立，非线性项只用四阶中心矩。故
$$
 \sup_\tau\widetilde E_\tau\int_\tau^0 1_{t<\sigma} k\|\tilde G\|^2dt\le C,\qquad
 \sup_\tau\widetilde E_\tau\int_\tau^0 1_{t<\sigma} k\sum_j\|\tilde T_j\|_1^2dt
      \le C\log(eR).                                               \tag{18}
$$
$\|\cdot\|_1$ 是核范数。所有公式仅用于停止前，未将原测度的例外概率直接冒充倾斜例外概率。

## 3. 通过 $z$ 保留 $J^2$，不丢一个概率因子

若非负连续适应积分 $A$ 在 $\widetilde P$ 下剩余条件期望一致不超过 $B$，对任意低历史连续非负 $Y$，有
$\widetilde E\int Y_t dA_t\le B\widetilde E\sup Y$。
对 $\{Y_t>x\}$ 从首次到达 $x$ 的停止时刻计后续积分，再对 $x$ 积分即可。应用到 (18)，以 $z$ 为权，得
$$
 E\int z_t^2dA_t=q\widetilde E\int z_t dA_t
   \le B q\widetilde E\sup z=B E[w\sup z]\le 2B E w^2 .
$$
最后一步在**原测度**下使用 Cauchy 与 Doob。首式使用 $A$ 有低历史适应的时间密度。对原 $G,T_j$，用未倾斜的剩余条件界和 $z^2$ 直接得到相同阶数。这一换权比只使用 $z\le1$ 多保留一个电影幅度。

用 $r=\operatorname{tr}MC$，$\tilde r=\operatorname{tr}M\tilde C$，$\tilde a_j=\operatorname{tr}M\tilde T_j$，有
$$
 K=z d,\qquad C_c=z(\tilde r-r+d^T M d).
$$
仅读取扩散系数即得
$$
 \begin{aligned}
 H_K&=z(\tilde G-G)+dG_Q^T,\\
 H_c&=z[\tilde a-a_M+2(\tilde G-G)^T M d]
          +(\tilde r-r+d^TMd)G_Q .
 \end{aligned}                                                     \tag{19}
$$
停前 $|d|,r,\tilde r$ 有固定绝对上界，$E\int|G_Q|^2\le2E w^2$，故 (15) 对停前部分成立。

## 4. 去停与原乘积方程

对 $W$ 的混合创新用原公式去停，避免在坏集合除以 $z$。写 $dQ=\sqrt2\,q_F\cdot dB$，用原始未倾斜投影，有
$$
 H_K=\operatorname{Cov}_\pi(\xi(Q-\bar Q),b_L)
       +2\pi[\xi q_{F,L}^T],
$$
$$
 H_c=\operatorname{Cov}_\pi((R_m-r)(Q-\bar Q),b_L)
        +2\pi[(R_m-r)q_{F,L}]-2G^T M K .
$$
第二式由固定 $m$ 的产品增益加中心变化 $-2G^T M K$ 得到。无 $q_F$ 的部分只含固定阶真实场矩，按 gain.md 同样去停。含 $q_F$ 的平方由条件 Cauchy 控制，例如上界 $C\pi|\xi|^4\pi|q_F|^2$。需要停止坏事件上时间积分的小量，不能只用固定时刻 $q_F$ 的高矩。以 gain.md 第 2 节在固定大偶数 $p_0>8$ 上的最大概率估计积分，可得 $E\sup_t(\pi|\xi|^4)^s$ 为多项式阶，任意预先固定 $s$ 可取 $p_0>4s$。又 $\int\pi|q_F|^2dt$ 的剩余条件期望至多常数，因 $Q$ 有界，先用全历史的二次变差再投影即可。按每次增加两倍条件界停时，得到该积分的所有固定阶矩有界。于是在 $\{\sigma<0\}$ 用 Hölder，余量为 $Ce^{-cR^2}$。

对非负 $W$，$K,C_c,H_K,H_c$ 对权均线性，常数权贡献为零，故 (19) 计算的正则化混合系数乘 $1+\eta$ 即还原。$E w^2\le 2(J^2+\eta^2)$。带符号时分正负部取和并用平方三角界。最后乘积 (16) 用时间与概率 Cauchy，原 $\int k |u|^2\|G\|^2$ 与 $\int k |u|^2|a_M|^2$ 的期望分别由停前条件界、层积分和 Doob 上包为 $Cp^2$、$Cp^2\log(eR)$ 加指数尾。再用 $E\int |G_U|^2\le 2p^2$、$E\int |G_Q|^2\le2J^2$ 及 (15)。

这证明了 $u_t C_{c,t}$ 的创新与交叉项费用。未包含 $2m^T M G$ 的完整均值方向，也未将 $H^TMH$ 与跨低历史条件均值合并。该边界对原相机的解释不可省略。
