# 同一条真实割线上的必要条件

[双场估计](PAIR_ZH.md)只管无权空间平均，[反射表示](../new_hypo/LOCAL_ESCAPE_ZH.md)只限制可能贡献发散的割线。本篇把两个结论放到**同一条**被灵敏度选中的长轨迹上。整个证明允许非零偏置和不对称稳态，也允许两场相差宏观量。

全篇沿用反射表示中的 $r,n,q,B,s=.12$，其中 $B$ 专指净耗散。另记
$$
 A=(X+Y)/2,\quad H=(X-Y)/2,\quad W=A^2+H^2/3,\quad
 p=n/\|n\|,\quad U=W-6aKA .
$$
对每个时刻置
$$
 Z=\int W\,dy,\quad C=\int (1-p^2)(U-Z)dy,\quad
 L=C-54\|\nabla p\|^2,\quad D_p=\int(p^2-1)^2dy .
$$
上横线表示在[联合热噪声条件](../new_hypo/THERMAL_BALANCE_ZH.md)中同一个终段 $I'=[\max(v,1),t]$ 上平均。记
$$
 d=\max\{.04,\ 1.04-\tfrac23\overline{\|H\|^2}\}.
$$

**结论**　对给定任意小容差 $\epsilon>0$，除了 $\overline q\le\epsilon$、$\overline B\le\beta+\epsilon$ 以及此前任一有限组热噪声条件，还可同时要求
$$
 \boxed{\quad
 \overline Z\ge6\beta+d-\epsilon,\qquad
 \overline L\ge d-\epsilon,\qquad
 16\sqrt{\overline {D_p}}\ge d-\epsilon.\quad}                    \tag{1}
$$
去掉无法满足这些条件的全部轨迹后，原半群 Lipschitz 差商的绝对误差仍为 $O_\epsilon(e^{-c_\epsilon t})$，对所有充分大的盒、所有初态及全窗 $0\le\beta\le.234$ 一致。若易感度发散，可以对角选取 $|I'|\to\infty,\epsilon\to0$。由反射表示第 5 节，任意固定物理体积里的割线平方质量趋零，允许区域随时间移动。式 (1) 还要求割线避开足够强的恢复区域，且这种相关收益付清所有空间梯度耗散后仍有严格盈余。若两解的时均平方距离在空间平均归一化下趋零，这项盈余至少为 $1.04-o(1)$。

## 1. 候选终段的转移

固定候选段，取其 $I'$ 起点为时刻零，长度为 $T$。若一种违例在任意确定初态下的概率对充分大 $T,V$ 都至多 $e^{-cVT}$，则[热噪声排除第 1 节](../new_hypo/THERMAL_BALANCE_ZH.md)证明原样适用。那里指数鞅只用来给定起点历史求坏事件概率。用 Markov 性直接代入上界，$T\ge t-v-1$，故对大盒可以取该节任意固定所需的指数。首段从时刻 1 开始是为保留小初距的存活因子。对 $q,B$ 先用更小容差，再因非负性改到 $I'$。

只需证明在存活到段末且 $\overline B\le\beta+\epsilon/24$ 下，每一条违例满足上述概率估计。若不然，有 $T,V\to\infty$ 和条件化后的路径律，其熵为 $o(VT)$。对 [PAIR 第 4 节](PAIR_ZH.md)的保留段 $J$，其长度占比趋 1，分段数是 $o(T)$。以 $E_J$ 表示在该律与保留时间上平均。取子列，令 $z$ 为 $E_J\int (X^2+Y^2)/2$ 的极限，$\beta$ 以下也表示其子列极限。则
$$
 z\ge6\beta+1.04,\qquad
 \lim E_J Z\ge 6\beta+.0426,\quad
 \limsup E_J\int W^2\,dy\le 12^2+12.5+3.5(12-1.04)<196,
 \quad\limsup E_J\|KA\|^2\le.5.                                  \tag{2}
$$
这里用 $W^2\le(X^4+Y^4)/2$ 及带宽。相应极限对任意条件事件列成立，均不要求事件与方向独立。

## 2. 两种角度度量

记 $J_*=\int_0^1 Db(Y+\theta(X-Y))\,d\theta$，$B_0=\beta-\langle p,J_*p\rangle$。反射噪声平行于割线，单位方向满足 $\dot n=J_*n-(\beta-B)n$。空间分部给出逐路径恒等式
$$
 6 B_0=Z-L,\qquad (\log\|n\|)'=B-B_0 .                           \tag{3}
$$
主动项用 $2\int p\nabla A\cdot\nabla p=\int p^2 KA$，投影只因对 $p$ 配对才可以去掉。$\sqrt{1-s}\le\|n\|\le1$，所以在整个 $I'$ 或在 $J$ 上两种耗散积分只差每段有界的端点。特别地，由 $B\ge0$，
$$
 E_J(6B_0)\le6\beta+\epsilon/4+o(1).
$$

## 3. 三项同时成立

先固定 $d$ 的一个分支。若为常数 $.04$，则 $\liminf E\overline Z\ge\lim E_J Z$。若为第二支，改用 $Z+\tfrac23\|H\|^2=\int(X^2+Y^2)/2$，丢弃时段仍为非负。因此第一条任一分支违例均与 (2) 矛盾。由 (3) 用更小容差即得第二条。

对第三条的违例，若为第二支，$\overline{\|H\|^2}$ 在事件上有界。用 (2) 和 (3) 在保留段上得
$$
 E_J C\ge E_J Z-6\beta-\epsilon/4-o(1)
 \ge E d-\epsilon/4-o(1).
$$
此处 $d$ 指所选分支，第二支使用 $E_J\|H\|^2\le E\overline{\|H\|^2}+o(1)$。另一方面，(2) 给
$$
 E_J C\le(\sqrt{196}+6a\sqrt{.5}+o(1))\sqrt{E_J D_p}.
$$
若 $d$ 随路径变化，先将违例按 $d\in[0,1.04]$ 划为长度至多 $\epsilon/4$ 的有限个小区间，保留一支及一个仍只有 $o(VT)$ 条件化熵的小区间。以上两个不等式与 $16\sqrt{\overline{D_p}}<d-\epsilon$ 矛盾。由有限并即证 (1)。

这里并未把 $q\to0$ 当成 $D_p\to0$。例如占据固定空间比例的非均匀方向，两者可分别为 $O(1/V)$ 和 $O(1)$。能否由带噪动力学排除带着真实相关性的这类方向，仍决定着临界问题。
