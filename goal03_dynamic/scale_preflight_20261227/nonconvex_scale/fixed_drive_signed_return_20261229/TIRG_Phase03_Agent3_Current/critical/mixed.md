# 真实两部标记下，独立控制中心混合创新

在 gain.md 的同一固定物理驱动、真实连续低历史、薄壳与质量窗下，处理 fn_field_actual_filter_retained_quartic 第 6 节中的另一项。这里取 $\kappa\asymp R^2$，$k(t)=e^{\kappa t}$，$-T\le t\le0$。$Q_t=E[w_0\mid\mathcal F_t]$，$w_0=UW_{\rm film}$，积分真实读数噪声后 $|w_0|\le1$。记 $q=E|w_0|$，$\bar Q_t=E[w_0\mid\mathcal L_t]$。上游符号 $G=\operatorname{Cov}_\pi(H,b_L)$，$K=\operatorname{Cov}_\pi(H,Q)$，$H_K/\sqrt2$ 是 $K$ 对标准低创新的扩散矩阵。

本节证明比单个固定方向更强的上界，矩阵范数均取 Hilbert–Schmidt：
$$
 \boxed{E\int k(t)\,\|G\|\,\|H_K\|dt
         \le C q\log(e/q)+C e^{-cR^2}.}                         \tag{8}
$$
实际 $\sum_j G_j^T M H_{K,j}$ 因而可在中心方程中单独计价，任意 $\|M\|_{\rm op}\le1$。不需要先与平均方向合并才抵消。推导不使用 $\operatorname{Cov}_\pi(Q,b_H)$ 的总变差。

## 1. 有界路径倾斜

先设 $0<w_0\le1$ 且有正下界，$d\widetilde P=w_0 dP/q$。以下矩均在同一个倾斜中计算，低观测轨道与动力学均是原模型的随机变量。记全状态漂移增加量为 $2u$。设 $dQ=\sqrt2\,v\cdot dB$，则 $u=v/Q$。全历史及低历史分别对条件密度鞅使用 $x\log x$，由总相对熵上界 $\log(1/q)$ 得
$$
 \widetilde E\int |u|^2\le\log(1/q),\qquad
 \widetilde E\int |G_Q/\bar Q|^2\le 4\log(1/q).                 \tag{9}
$$
第二式来自 $d\bar Q=G_Q\cdot dI/\sqrt2$。初值对总熵的贡献非负，不需要初值与读片独立。

记 $\tilde\pi_t$ 为 $\widetilde P$ 下同一 $\mathcal L_t$ 的后验，$\tilde m=\tilde\pi H$，$d=\tilde m-m$。Bayes 公式精确给
$$
 K=\bar Q d,\qquad
 H_K=\bar Q(\tilde G-G)+d\,G_Q^T,                                \tag{10}
$$
其中 $\tilde G/\sqrt2$ 是 $\tilde m$ 相对低创新的扩散，包含倾斜控制引起的全部信号变化。第二式只取扩散系数，低创新在等价换测度时漂移变化而扩散不变。若后验中 $u$ 依赖整段过去，所有投影均按全历史条件期望计算，并不需要 $u$ 为当前状态函数。低历史的布朗表示可由同一有限盒下非退化低噪声与截断漂移的参考 Wiener 测度得到。也可直接由原 $dK,d\bar Q,dm$ 的创新方程对商取 Itô 读出 (10)。

## 2. 倾斜方差控制 $\tilde G$

$\tilde V=\tilde\pi|H-\tilde m|^2$ 的低历史漂移为
$$
 2\tilde\pi[(H-\tilde m)\cdot(b_H+2u_H)]+2n-\tfrac12\|\tilde G\|^2 .
$$
这是对 $\tilde\pi|H|^2-|\tilde m|^2$ 的可选投影及 Itô 分解。由同一低状态收缩，减去低可测的 $b_H(L,\tilde m)$ 后再用 Young，得到
$$
 \partial_t\widetilde E\tilde V
 \le -\Lambda\widetilde E\tilde V+2n
       +4\Lambda^{-1}\widetilde E|u_H|^2
       -\tfrac12\widetilde E\|\tilde G\|^2 .                    \tag{11}
$$
所有式子可先对有限盒及截停矩积分，或用固定正下界的权使投影鞅平方可积。$\tilde G$ 的结论也由 (11) 取 Fatou 得出。

为避免对 $k'$ 与 $\Lambda$ 比较作任何额外要求，逐时用
$$
 \widetilde E\tilde V\le\widetilde E |H-m|^2
       \le C[1+R^{-2}\log(1/q)].
$$
最后一步由真实后验 $E|H-m|^p\le 2^p[(n+p-2)/\Lambda]^{p/2}$ 取偶整数 $p\ge 2\max(1,\log(1/q))$ 且不超过该数加 2，按 Hölder 额外因子 $q^{-2/p}\le e$。用 (9) 及 $\int k\le C/R^2$、$\int k'\le1$ 对 (11) 分部积分，得
$$
 \widetilde E\int k\|\tilde G\|^2\le C[1+R^{-2}\log(1/q)].        \tag{12}
$$

## 3. 原均值增益与稀有控制的乘积

沿用 gain.md 的停止时刻 $\sigma$。原 $V_2=\pi|\xi|^2$ 在停前有固定上界，其漂移不超过 $2n-\|G\|^2/2$。故从任意低历史停止时刻到终点的
$A=\int 1_{t<\sigma} k\|G\|^2dt$ 剩余条件期望至多 $C$。从每个水平首次增加 $2C$ 处重启，条件 Markov 不等式给 $P(A\ge2Cj)\le2^{-j}$。因此
$$
 q\widetilde E\int k\|G\|^2\le C q\log(e/q)+C e^{-cR^2} .    \tag{13}
$$
去停止的部分由原 $G$ 的固定阶多项式矩及 $w_0\le1$ 直接估计。还需要带 $d$ 的版本。由于 $|d|^2\le\tilde\pi|H-m|^2$，$G$ 对低历史可测，
$$
 q\widetilde E\int k |d|^2\|G\|^2
 \le E\left[w_0\int k |H-m|^2\|G\|^2\right]
 \le C q\log(e/q)+C e^{-cR^2}.                                 \tag{14}
$$
第二步逐固定时刻将 $|H-m|$ 在足够大常数处截断。原未倾斜的 $p=2\lceil R^2\rceil$ 范数有一致上界，故异常概率 $O(e^{-cR^2})$，高矩 Hölder 和 Fubini 支付带 $G$ 部分。没有在路径倾斜之后仍假定信号与后验独立。

## 4. 合并及中心方程

由 (10) 及 $G,d,G_Q$ 的低可测性，(8) 左侧至多
$$
 q\widetilde E\int k\,[\|G\|^2+\|G\|\|\tilde G\|
                       +|d|\|G\|\,|G_Q/\bar Q|] .
$$
第二项用 (12)、(13) 和 $2ab\le a^2+b^2$，第三项用 (14)、(9) 和 $k\le1$。这就给出 (8)。一般非负权可先换成 $(w_0+\eta)/(1+\eta)$，因 $H_K$ 关于标记线性且常数部分为零，取极限无须处理 $\bar Q=0$ 上的比值。带符号时分别对正负部应用，再用 $q_+\log(e/q_+)+q_-\log(e/q_-)\le q\log(2e/q)$。

特别地，对 $R_m=\xi^T M\xi$，上游 $\operatorname{Cov}_\pi(R_m,Q)$ 的漂移包含
$$
 -\tfrac12 a_M\cdot G_Q-\sum_jG_j^T M H_{K,j}.
$$
由 (7)、(8) 这两项的快核时间积分即使**分别取绝对值**，期望之和仍为
$O(q\sqrt{\log(eR)}\log(e/q)+e^{-cR^2})$。这两项已不需要投影热力学源的粗全场控制。和完整 $H^TMH$ 比较时仍有 $2m^T M G$，且此处不宣称 $\tilde m$ 与 $m$ 逐方向之差小，也不把未知的两臂标记替换成单次已知历史。
