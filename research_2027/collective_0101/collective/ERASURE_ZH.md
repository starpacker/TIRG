# 任意比例同时删去多模的双向定理

原三维 M1、零外场、固定驱动、真实尖球及 $0\le\beta\le.234$，采用[整块有号界](BLOCK_ZH.md)的 $V,D,b,\mu$。这里寻求与整块易感度双向等价的量。代价是在被考察的块内允许保留少数坐标。**有限秩可以只保留三个真实坐标，任意大秩可以只保留任意小的固定比例。** 所有操作只对原场的统计函数作代数处理，原路径没有重加权或改动力学。

## 1. 两个结论

任取一组规范正交实 Fourier 坐标 $A$，数量 $n\ge4$，可取零模和一整批低频。无需波数趋零。写
$$
 u_i=\langle X,e_i\rangle,\qquad S_A=\sum_{i\in A}\operatorname{Var}_\mu u_i .
$$
非零频率锚点 $c_i=0$。若有零模，$c_0$ 用[零模单快照式 (1) 前](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/SNAPSHOT_ZH.md)的任一实根，即
$$
 (\beta-E\|\psi\|^2/6)c_0-c_0^3/18+
      E(a\|\nabla\psi\|^2-\textstyle\int\psi^3/18)=0,\qquad
 \psi=X-\int X .
$$
这是固定的总体校准量，$|c_0|\le C$ 且 $E|u_0-c_0|^2\le C\operatorname{Var}_\mu u_0$。不要求从单份快照估计这个常数。

给定保留集合 $B\subseteq A$ 和因子 $t>0$，令
$$
 Q_{B,t}X=X+\sum_{i\in A}(t\mathbf1_{i\in B}-1)(u_i-c_i)e_i,\qquad
 f^{B,t}_i(X)=\langle e_i,b(Q_{B,t}X)\rangle,\quad i\in A\setminus B.
$$
它在 $A$ 内只读 $B$。$t=1$ 时保留坐标不作任何缩放。固定 $h>0$，令
$$
 I_h(f)=h^{-1}\int_0^h e^{-(h-s)} f(X_s)\,ds,\qquad
 p_h(f)(X)=h^{-1}\int_0^h e^{-(h-s)}(P_s f)(X)\,ds
$$
其中 $P_s$ 是原全场半群。方差均在**给定保留集合后**求，集合的随机性不作为信号。

**有限秩，单快照。** 对任意固定 $N$，$4\le n\le N$，存在统一 $h_N>0$，每个固定 $0<h\le h_N$ 有
$$
 \boxed{\quad VS_A\asymp_{N,h} n+V\!
 \sum_{B\subseteq A,\,|B|\le3}\ \sum_{i\in A\setminus B}
 \operatorname{Var}_\mu\!
   \left[p_h(f^{B,1}_i)(Q_{B,1}X)\right].\quad}                      \tag{1}
$$
**零模和三对第一壳的专门结论。** 当 $A$ 恰为这七个坐标时，式 (1) 右侧可只取 $|B|\le2$，即每项同时删掉至少五个，保留至多两个。式 (1) 是若干不同保留集合的总判据，不要求任意指定的两个坐标都能检出。若左侧发散，则右侧最大单项乘 $V$ 也发散。删去的坐标在求 $p_h$ 时只用锚点初始化，随后按原方程运行，测试 $f$ 自身仍然不读那些坐标。

**任意秩，固定真实时间窗。** 给定任意固定 $0<\alpha<1$，作一次独立均匀随机排序 $\pi$，全窗不变。取
$$
 k=\max(1,\lfloor\alpha(n-1)/3\rfloor),\quad
 B_j=\{\pi_1,\dots,\pi_{jk}\},\quad t_j=(n-1)/(jk),\quad j=1,2,3 .
$$
只读块内共同保留的 $3k\le\max(3,\alpha(n-1))$ 个坐标，做三种确定性缩放，所有目标均在它们**之外**。置
$$
 T_\pi=\sum_{j=1}^3\ \sum_{i\in A\setminus B_3}
                \operatorname{Var}_\mu I_h(f^{B_j,t_j}_i).
$$
则对每个固定 $h>0$，充分大的盒一致有
$$
 \boxed{\quad VS_A\asymp_{\alpha,h} n+V E_\pi T_\pi,\qquad
         E_\pi T_\pi^2\le C_{\alpha,h} S_A^2.\quad}                   \tag{2}
$$
若 $VS_A/n\to\infty$，则有与秩和盒长无关的 $p,c,C>0$ 使
$\Pr_\pi(c S_A\le T_\pi\le C S_A)\ge p$ 对充分大盒成立。因此这种等价性不会仅靠概率趋零的特殊集合维持。

## 2. 原真实动力学的输入

定义 $g_i=f_i^{A\setminus\{i\},1}$。引用冻结[零模式 (3)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/SNAPSHOT_ZH.md)和[任意非零模式 (1)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/ALL_MODES_ZH.md)的真实时间窗定理，有
$$
 S_A\asymp_h Dn+\sum_{i\in A}\operatorname{Var}_\mu I_h(g_i),\qquad
 S_A\le C\left(Dn+\sum_i\operatorname{Var}_\mu I_h(g_i)\right)
             \quad(0<h\le1).                                        \tag{3}
$$
第二式常数还和 $h$ 无关。其来源是上述证明的指数滤波 $J_h-e^{-h}J_0$ 在二范数中的下界 $(1-e^{-h})\|J_0\|_2$，再除以 $h$。$Eg_i=0$，由零模锚点和平移对称性。特别是 $S_A\ge cDn$。

还使用同两篇证明中的真实矩和梯度界。$Z=\|X\|^2,\ Q=\int X^4$ 在真实稳态有各固定阶统一矩，某固定大 $M$ 以上有 $\Pr(Q>M)\le Ce^{-cV}$。$0\le s\le1$ 时 $E_x Q(X_s)\le C(1+Q(x))$，全场流导数二范数一致有界。实际保留球内 $\|e_i\|_\infty,\|\nabla e_i\|_\infty\le\sqrt2$。

## 3. 任意秩下的精确插值

条件于 $i\notin B_3$，$B_j$ 在 $A\setminus\{i\}$ 中均匀取 $m=jk$ 个。对固定 $X$ 展开 $f_i^{B_j,t_j}(X)$，其关于其余 $n-1$ 个块内中心坐标的次数不超过 3。一个总次 $d\ge1$、涉及 $l$ 个不同坐标的单项，在条件平均后乘
$$
 t^d\frac{(m)_l}{(n-1)_l}
   = t^{d-l}\prod_{r=1}^{l-1}\frac{n-1-rt}{n-1-r},\qquad t=(n-1)/m, \tag{4}
$$
其中 $(m)_l$ 是降阶乘。常数项不变。上式次数至多二，在 $t=1$ 恰为 1。故存在仅由 $t_1,t_2,t_3$ 确定的实插值权 $a_j$，使
$$
 g_i(X)=\sum_{j=1}^3 a_j E_\pi[f_i^{B_j,t_j}(X)\mid i\notin B_3] .    \tag{5}
$$
因为 $t_j=t_1/j$ 且 $0<1/t_1\le1/3$，在固定节点 $1,1/2,1/3$ 对 $1/t_1$ 插值，权一致有界。这是同一份原场上的恒等式，适用于每一时刻，允许主动二次项和三次项彼此抵消。

$\Pr(i\notin B_3)=1-3k/n\ge\min(1/4,1-\alpha)$。对 (5) 作时间滤波、按原测度中心化，再用 Jensen、Cauchy、求和及 (3)，即得 $S_A\le C_{\alpha,h}(Dn+E_\pi T_\pi)$。该方向不需关于各模式相关性的假设。

## 4. 随机排序不会制造额外的超热方差

固定 $X$，记 $r^2=\sum_{i\in A}(u_i-c_i)^2$，$\Delta=Q_{B_j,t_j}X-X$。对任意固定正整数 $p$ 和每个空间点 $y$，
$$
 E_\pi\big(|\Delta(y)|^{2p}+|\nabla\Delta(y)|^{2p}\big)
       \le C_{p,\alpha} r^{2p}.                                     \tag{6}
$$
证明时取 $a_i=(u_i-c_i)e_i(y)$ 或将 $e_i(y)$ 换成其偏导。$t_j\le6/\alpha$，$E_\pi\sum_i(t_j\mathbf1_{i\in B_j}-1)a_i=-\sum_i a_i/n$ 的绝对值至多 $C r/\sqrt n$。对中心化和用独立同分布子集 $B'$ 作 Jensen。给定两集合的交及对称差，对称差的两侧等势且分配均匀。可先在对称差上作均匀完美配对，再对每对独立选正负号，决定哪一个指标放入哪侧。两和之差就成为独立符号乘 $(a_i-a_l)$ 的和。由 $\cosh x\le e^{x^2/2}$ 及 $\sum_{\rm pairs}(a_i-a_l)^2\le2\sum_i a_i^2\le4r^2$ 得 (6)。不使用微观场的空间独立性。

$\|\Delta\|+\|K\Delta\|\le C_\alpha r$。按 $X$ 固定时的排序四范数，原球二范数投影压缩及 (6) 给
$$
 \big(E_\pi\|b(X+\Delta)-b(X)\|^4\big)^{1/2}
    \le C_\alpha\big[(1+Q+Z)r^2+(1+Z)r^4+r^6\big] .                  \tag{7}
$$
具体地，先用 $L^2_\pi$ 三角把空间积分移到外面。三次项逐点用 $|X|^2|\Delta|,|X||\Delta|^2,|\Delta|^3$，主动项用 $|\nabla X||\nabla\Delta|,|\nabla\Delta|^2$。这些乘积取四范数最多需要 $p=6$。由 $E_\mu r^2\le C S_A$，$r^2\le C(1+Z)$，对 $Q$ 的尾界分割后 (7) 右侧的真实期望至多 $C_\alpha(S_A+e^{-c'V})\le C'_\alpha S_A$。

原真实力向量在 $A$ 上投影后的 $I_h$ 方差迹至多 $C_h(S_A+Dn)$。这由
$$
 h I_h(b_i)=u_i(h)-e^{-h}u_i(0)-\int_0^h e^{-(h-s)}u_i(s)ds
                       -\sqrt{2D}\int_0^h e^{-(h-s)}dW_i(s)
$$
中心化后直接得到。对新力与原力的差，用 $I_h$ 的 Jensen、平稳性和 (7)，把排序二范数移入真实期望，得
$$
 \|T_\pi\|_{L^2_\pi}\le C_h(S_A+Dn)
    + C\sum_{j=1}^3 E_\mu
       \big(E_\pi\|b(Q_{B_j,t_j}X)-b(X)\|^4\big)^{1/2}
    \le C_{\alpha,h} S_A .
$$
于是 (2) 完成。若 $Dn=o(S_A)$，由 $E_\pi T_\pi\ge c'S_A$ 和上面的二矩界作 Cauchy，$\Pr(T_\pi\ge c'S_A/2)$ 有一致正下界。再用 Markov 去掉 $T_\pi>C S_A$ 得所述概率结论。

## 5. 有限秩只保留三个实坐标，且可删掉全部未来噪声

设 $4\le n\le N$，固定 $i$，以 $B$ 在 $A\setminus\{i\}$ 中取 $m$ 个，改用不重标的 $t=1$。则 (4) 的乘子变为 $(m)_l/(n-1)_l$，关于 $m$ 至多三次。在 $m=0,1,2,3$ 插值到 $n-1$ 即得 $g_i$，权只依赖 $n$。如同第 3 节，$0<h\le1$ 有
$$
 S_A\le C_N\left(Dn+
    \sum_{|B|\le3}\ \sum_{i\in A\setminus B}\operatorname{Var}_\mu I_h(f_i^{B,1})\right).
                                                                         \tag{8}
$$
若 $A$ 是零模与三对第一壳，$g_i$ 中没有由其余块内坐标组成的三次单项。确实，零模目标要求三个第一壳波矢之和为零，整数坐标和的奇偶性排除这一点。第一壳实目标沿某一坐标轴，可平移使其为余弦。删去后，块内只剩该轴上的正弦及与该轴无关的函数。故块内任意三次乘积与目标的内积为零，因为 $\int_0^{2\pi}\cos t\sin^j t\,dt=0$。主动项本就至多二次，任何含块外坐标的三次单项至多涉及两个块内坐标。因此只需 $m=0,1,2$ 插值，式 (8) 及以下证明皆可限制到 $|B|\le2$。

对任一这样的 $B$，未重标的扰动 $\Delta$ 满足
$\|\Delta\|_\infty+\|\nabla\Delta\|_\infty\le C_N r$，故第 4 节论证直接给出每项至多 $C_{N,h}S_A$。此上界可以依赖 $h$，(8) 的常数则不依赖 $h$。

记 $f=f_i^{B,1}$。对任意完整初态 $x$，$\|\partial f(x)\|\le C_N(1+\sqrt{Q(x)})$ 且 $\partial f$ 在每个被删坐标上为零。第一式由 $Q(Q_{B,1}x)\le C_N(1+Q(x))$ 和投影力分部直接估计，三次项用 $\|e_i\|_\infty\le\sqrt2$。由第 2 节的流导数界、真实平稳性和半群鞅等距，
$$
 \|I_h(f)-p_h(f)(X_0)\|_{L^2(\mu,\mathrm{path})}\le C_N\sqrt{Dh}.
$$
具体地 $E\operatorname{Var}(f(X_s)\mid X_0)=2D\int_0^s E_\mu\|\partial P_l f\|^2dl\le C_N Ds$，再用时间 Jensen。

再对被删子空间中的单位方向 $v$，取初值切向 $v_s$。由 $\|Db(X)v\|\le C_N(1+\sqrt Q)$ 和变分方程，
$$
 E_x\|v_s-v\|^2\le C_N s^2(1+Q(x)),\qquad
 |\partial_v P_s f(x)|
   =|E_x\langle\partial f(X_s),v_s-v\rangle|
          \le C_N s(1+Q(x)).
$$
第一式把 $v_s-v$ 用流导数传播源 $Db(X_l)v$，再用第 2 节的初态四矩界。沿 $X_0$ 至 $Q_{B,1}X_0$ 的初值线段，四矩同样至多 $C_N(1+Q(X_0))$，故
$$
 \|p_h(f)(X_0)-p_h(f)(Q_{B,1}X_0)\|_{L^2(\mu)}
       \le C_N h\|(1+Q)r\|_{L^2(\mu)}
       \le C'_N h \sqrt{S_A}.
$$
最后用指数尾界。两式中心化后仍然成立。代入 (8)，将 $C_N h^2 S_A$ 吸收到左侧，反向使用实际 $I_h$ 方差上界，即得 (1)。

**边界。** (1) 是秩有统一上界时的结论，不可把其常数当作 $N\to\infty$ 一致。任意秩的 (2) 用真实路径。权 $t_j$ 只乘测试量里的保留振幅，不改变时间演化。两式都还使用块外的全部场，且在不同的实坐标保留集上做比较。这些剩余量是否自身产生集体慢反馈依然未决。三这个上限来自原漂移的次数，并不表示临界系统只有三个活跃模式。

## 6. 同一批删除操作上的有号等时判据

还有一个直接保留联合反馈符号的版本。它允许在一次交叉统计中读取目标坐标和一个全场权，因而与只读剩余量的 (1)、(2) 有不同用途。以下所有协方差均取真实稳态，无需慢化或涨落极限。

对零模取 $W_0=H(q-c_0)$，这里 $H$ 用 [SECANT 式 (7)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/SECANT_ZH.md) 的原转移正权。对每个非零实坐标 $i$，把其相位设为 0，令同频两坐标 $z=(u_i,v_i)=\rho(\cos\gamma,\sin\gamma)$，取
$$
 W_i=2H_k\rho(\cos\gamma-\cos3\gamma+\cos5\gamma).
$$
$\rho=0$ 时置零，$H_k$ 用[相位对式 (2) 后](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/PAIR_ZH.md)的正权。此处 $H_k$ 的下标沿用原文的物理波矢，式 (9) 的 $3k$ 仍指第 1 节的整数保留数。即便 $A$ 没有包含另一相位，其值仍用于此权。定义
$$
 C_j=E_\pi\sum_{i\in A\setminus B_3}
       \operatorname{Cov}_\mu(W_i,f_i^{B_j,t_j}).
$$
用 (5) 的同一组带符号系数，有一致正常数 $c,C_\alpha$ 满足
$$
 \boxed{\quad
  c S_A-C_\alpha Dn\le
   \frac{\sum_j a_j C_j}{1-3k/n}\le C_\alpha S_A,\qquad
       |C_j|\le C_\alpha S_A .
 \quad}                                                               \tag{9}
$$
前一项归一化后恰是 $\sum_{i\in A} E W_i g_i$，因 $E g_i=0$。每个 $W_i$ 是由原模型和频率确定的同一个真实态函数，不按删除次序再选择。此式未声称每个 $C_j$ 都为正。

**证明。** 零模满足 $b_0=g_0-\lambda(q-c_0)$，其中 $\lambda\ge\ell$ 为 SECANT 式 (1) 的实际割线。对 $H(q-c_0)^2$ 用稳态公式，
$$
 2 E W_0 g_0=E[(2\lambda H-\mathcal L H)(q-c_0)^2]+O(D).
$$
因 $2\lambda H-\mathcal L H\ge1/3$ 且绝对值至多 $C(1+Z)$，由统一尾界及锚点比较得到所需双边估计。用 $g_0=b_0+\lambda(q-c_0)$ 同理有 $|E W_0 b_0|\le C\operatorname{Var}q$。

非零模对令 $b_z$ 为真实漂移在该对的投影，$d_*=9|k|^2-\beta+(2Z-|z|^2)/12$。若把测量方向移到相位 $\theta$，对应 $g_\theta$ 满足
$$
 g_\theta=n_\theta\cdot(b_z+d_*z)+\rho\cos(\theta-\gamma)h_\theta,
 \qquad n_\theta=(\cos\theta,\sin\theta),
$$
其中 $h_\theta$ 只含二、四次谐波，见相位对证明。因
$2(\cos v-\cos3v+\cos5v)\cos v=1+\cos6v$，
按角平均后 $h_\theta$ 完全消失。$H_k$ 平移不变，故真实平移对称性给
$$
 E W_i g_i= E H_k z\cdot(b_z+d_*z),\qquad
 E W_i b_i= E H_k z\cdot b_z .
$$
无需对 $W_i$ 在原点求二阶导。直接对 $H_k|z|^2$ 用生成元，
$$
  2 E W_i g_i=E[(2d_*H_k-\mathcal L H_k)|z|^2]+O(D).
$$
$2d_*H_k-\mathcal L H_k\ge1/3$ 且 $|\mathcal LH_k|+|d_*|\le C(1+Z)$。平移给出 $E|z|^2=2\operatorname{Var}u_i$。故该式同样给所需双边界和 $|E W_i b_i|\le C\operatorname{Var}u_i$。以上 $O(D)$ 包括权的共同噪声修正，用一阶导与总体矩界直接控制。

最后 $E b_i=0$，$\sum_{i\in A} E W_i^2\le C S_A$。每个 $C_j$ 换成真实 $b_i$ 后的绝对值至多 $C S_A$，换回的误差由 Cauchy 和 (7) 至多 $C_\alpha S_A$。这证明 (9)。这项必要的同向反馈能否在原深负质量的真实稳态实际出现仍然未知。
