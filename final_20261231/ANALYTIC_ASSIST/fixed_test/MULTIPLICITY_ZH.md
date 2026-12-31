# 有号时钟抵消必须产生多少个真实慢方向

承接 [稳态尾部与电流](STEIN_CLOCK_ZH.md)、[双时刻观测时钟](OBSERVED_CLOCK_ZH.md) 和 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md)。原物理尖球 M1，零外场，$0\le-\tau\le.234$，$D=1/V$。记 $f=q-m,\ m=E q,\ s^2=E f^2$，$p$ 为 q 的真实密度，$B(x)=p(x)k(x)=\int_x^\infty (y-m)p(y)dy$。以下都用**真实有号**时钟
$$
 \psi=(-L)^{-1}f,\qquad A=D E\|\partial\psi\|^2=s^2 T_q,\qquad
 T_m=\frac V{s^2}\int B^2/p .
$$
固定 M 足够大，取 $|x|\le M$，定义
$$
 K_x=\frac{B(x)}{\sqrt{p(x)A}},\qquad
 W_x=\sqrt{\frac A{p(x)}},\qquad
 k(x)=K_x W_x,\qquad H_x=c_M\min\{k(x),\sqrt{k(x)T_q}\}.
$$
这里的 $H_x$ 是本文多方向共同保持的时长，与前文单台阶观测窗分开定义。

**定理。** 当 $K_x$ 超过固定常数时，真实稳态中存在维数至少 $c_M K_x$ 的中心化子空间 $\mathcal U\subset L^2(\mu)$。其中所有函数都是同一个真实 Poisson 解 $\psi$ 的函数，任意 $g\in\mathcal U$ 同时满足
$$
 \boxed{\quad
 D E\|\partial g\|^2\le\frac{C_M}{k(x)}E g^2,\qquad
 E\sup_{0\le t\le H_x}|g(X_t)-g(X_0)|^2\le\frac14 E g^2 .
 \quad} \tag{1}
$$
特别地 $\|P_t g-g\|_2\le\|g\|_2/2$ 在整段时间对同一子空间成立。第二项控制真实过程，不由第一项单独推出。这里没有声称非自伴生成元有相同数量的真实小特征值。

令 $K=\max_{|x|\le M} K_x$。则对充分大的盒，
$$
 K^2\ge c_M\frac{T_m}{V T_q},\qquad
 k(x)\ge c_M K_x^2/V,\qquad H_x\ge c_M' K_x/V\quad(K_x\ge1). \tag{2}
$$
所以若标量基准 $T_m$ 随体积指数增长，而真实有号时钟 $T_q$ 至多幂次增长，就必须存在**指数多个独立方向，其整个张成空间在指数长时间内保持记忆**。这个必要条件不需先证任何条件切片 Poincaré 界。反过来，若已有任意理由排除这样的多重慢方向，静态和有号时钟就不能出现上述指数分离。下文并未假设或证明该排除。

## 1. 单个阈值迫使真实 Poisson 解反集中

以下省略 $x$ 的下标，$p=p(x), B=B(x), K=K_x, W=W_x$，各常数可依赖 M。先取 $x\ge m$。定义正有限测度 $\nu$ 在实轴上为
$$
 \nu(J)=E[f\mathbf1_{\{q>x\}}\mathbf1_{\{\psi\in J\}}],\qquad
 \nu(\mathbb R)=B.
$$
若 $x<m$，换为 $-f$ 和事件 $q<x$，总质量仍为 B，以下只需相应改变符号。对每个长度不超过 $2W$ 的区间 J，有
$$
 \nu(J)\le C_M\sqrt{pA}= C_M B/K . \tag{3}
$$

取 [平滑台阶](OBSERVED_CLOCK_ZH.md) 第 1 节的 $h=h_x(q)$，过渡区 $|q-x|\le1/V$。由其中的密度比与条件漂移估计，
$$
 E|Lh|\le C_M p,\qquad D E\|\partial h\|^2\le C_M p,\qquad
 E[|f||h-\mathbf1_{\{q>x\}}|]\le C_M p/V .
$$
再取光滑实函数 F，$0\le F'\le1$，在 J 上 $F'=1$，且 $\|F\|_\infty\le C W,\ \|F''\|_\infty\le C/W$。用 $L\psi=-f$ 与稳态乘积公式，
$$
 E[h f F'(\psi)]
 = E[F(\psi)Lh]+D E[h F''(\psi)\|\partial\psi\|^2]
     +2D E[F'(\psi)\langle\partial h,\partial\psi\rangle] .
$$
固定盒可直接用稳态 Itô 公式与局部化，导数有界和 $A<\infty$ 支付余项。左端替换成真正的单侧质量只损失 $C_M p/V$。因此
$$
 \nu(J)\le C_M[pW+A/W+\sqrt{p A}+p/V].
$$
由真实一阶 Ward 等式 $1=E\int (X^2/6-\beta)\partial\psi$ 与四阶矩界，有 $A\ge c/V$，其中 $\beta=-\tau$。又 $\sup p(\cdot)\le C\sqrt V$，故 $p/V\le C\sqrt{p A}$。代入 W 得 (3)。在左侧分支使用 $h=1-h_x$ 和 $-F$ 即可。

为了把 (3) 转换成真实概率质量，需避免单侧载荷过度偏重很远的 q。按照 STEIN_CLOCK_ZH.md 第 1 节和 OBSERVED_CLOCK_ZH.md 第 1 节，$p(x)\ge e^{-C_M V},\ B(x)\ge c_M p(x)/V^2$。于是存在固定 $M'>M$ 使得
$$
 E[|f|\mathbf1_{\{|q|>M'\}}]\le B/2 .
$$
此处只用了真实的体积指数四阶尾。把 $\nu$ 再限制到 $|q|\le M'$ 形成 $\nu_0$，它的总质量至少为 $B/2$，仍有 (3)，且
$\nu_0(J)\le C_M\mu(\psi\in J)$。

## 2. 构造大量互不相交的试探

将实轴按宽 W 划为半开格。每格的 $\nu_0$ 质量至多 $C_M B/K$。从有限多个连续格子中截取至少 $B/3$ 的总质量。自左向右贪心分组，每次总质量达到 $B/K$ 即结束该组。完整组质量在 $[B/K,(1+C_M)B/K]$ 内，最后未满一组舍去。只取每隔一组的完整组，得到至少 $c_M K$ 个相距不小于 W 的闭区间 $I_i$，每个区间有 $\mu(\psi\in I_i)\ge c_M B/K$。以上只需 K 超过固定常数，格端点原来的半开约定避免重复计数。

取 $g_i=G_i(\psi)$，$0\le G_i\le1$，在 $I_i$ 上为 1，支撑至多向两端延伸 $W/3$，且 $\|G_i'\|_\infty\le C/W$。这些函数及其导数支撑互不相交，故
$$
 E g_i^2\ge c_M B/K,\qquad
 \sum_i D E\|\partial g_i\|^2\le C A/W^2=C p. \tag{4}
$$
真实稳态路径上有
$$
 \psi(X_t)-\psi(X_0)=-\int_0^t f(X_v)dv+
 \sqrt{2D}\int_0^t\langle\partial\psi(X_v),dW_v\rangle .
$$
这里积分中的 $W_v$ 指布朗运动。漂移用 Cauchy，鞅用 Doob，即得
$$
 E\sup_{t\le H}|\psi(X_t)-\psi(X_0)|^2\le C(s^2 H^2+A H).
$$
由于单条路径可能依次访问多个试探的支撑，在取时间上确界时需要额外说明。固定一条路径，记 $d=\sup_{t\le H}|\psi(X_t)-\psi(X_0)|$。若 $d<W$，至多固定个数的支撑能被访问，每项变化至多 $C d/W$。若 $d\ge W$，至多 $C(1+d/W)$ 个支撑能被访问，每项变化至多 1。两种情形均得
$$
 \sum_i E\sup_{t\le H}|g_i(X_t)-g_i(X_0)|^2
 \le C(s^2 H^2+A H)/W^2 . \tag{5}
$$
取定理的 H，因为 $W^2=A/p,\ k=B/p$，最后一项不超过 $C(c_M^2+c_M) B$。选择 H 的系数充分小，结合 (4)、(5)，可保留至少一半试探，使每个同时满足
$$
 D E\|\partial g_i\|^2\le C_M p/K,\qquad
 E\sup_{t\le H}|g_i(X_t)-g_i(X_0)|^2\le E g_i^2/8 .
$$
第一式通过放大固定常数丢弃至多四分之一，第二式由各自二范数平方的下界可丢弃至多四分之一。

对 $g=\sum a_i g_i$，二范数和 Dirichlet 能量都直接平方相加。任意给定的起止两个时间，至多两项差非零，故其路径变化的平方至多为各项变化平方乘 $2|a_i|^2$ 后的和。于是 (1) 对整个张成空间成立。与均值为零的超平面相交，维数至多减少 1，定理得证。

## 3. 没有指定阈值时如何使用

由 STEIN_CLOCK_ZH.md 的尾部吸收，
$$
 \frac{T_m}{V T_q}\le 2\int_{-M}^M K_x^2 dx\le4M K^2.
$$
又有 $B(x)\le E|f|\le C$，$A\ge c/V,\ T_q\ge c/V$，从 $k(x)=A K_x^2/B(x)$ 即得 (2)。全程未使用新物理积分或确认集。结果允许有号时钟受慢环流抵消，但给出这种抵消在原路径上的多重性代价，仍未据此判定 Gate D。
