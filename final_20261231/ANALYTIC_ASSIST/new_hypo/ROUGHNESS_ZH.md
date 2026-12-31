# 扩展的临界候选方向必须持续产生有限波数

原 M1 的单位方向即使不接近单一 Fourier 模，只要它在空间上越来越缓慢地变化，就不能在正比例体积上保持非零。证明使用两个噪声二次变差和方向的实际运动方程。它对有号切向与反射割线都成立，无需低模自主 Markov 假设。

## 1. 判定

沿用[有号变分](SIGNED_PATH_ZH.md)与[局域排除](LOCAL_ESCAPE_ZH.md)的实际模型、$s=.12,\ M=(I-sK)^{-1}$。取以下任一方向。

* 一条真实轨道 $X$ 的前向切向，初向量根据初态选定，归一为 $\|n\|_M=1$。置 $Y=X$。
* 两条真实边缘 $X,Y$ 沿割线反射，在所考虑的时段内尚未碰合，$n=(X-Y)/\|X-Y\|_M$。

取 $A=(X+Y)/2,\ C=(X-Y)/2,\ W=A^2+C^2/3$。令 $B$ 为相应的非负耗散，即[有号变分](SIGNED_PATH_ZH.md)式 (1) 或[局域排除](LOCAL_ESCAPE_ZH.md)式 (2) 左边。在两种情形，单位方向都无直接鞅项，逐路径
$$
 \dot n=-9K n+B n-P(W n)/6+2aP(\nabla A\cdot\nabla n).            \tag{1}
$$

对任意 $T,R\to\infty,\ 0\le\beta\le.234$，允许初态任意，给定初态后的路径相对熵平均为 $o(VT)$。所有结论都在这条受偏置的路径律下取期望。写横线为时间平均。若 $E\overline B=O(1)$，则
$$
 \boxed{\qquad E\overline{\|\nabla n\|^2}\to0
 \quad\Longrightarrow\quad E\overline{\int |n|dy}\to0 .\qquad}   \tag{2}
$$
这里 $\int dy=1$。等价地，对任意固定 $M_0$，幅度 $|n|\le M_0$ 的部分所携带的二次质量趋零，证法用 $|n|^2{\bf1}_{|n|\le M_0}\le M_0|n|$ 及尾部 Cauchy。于是即使允许次广延尖峰叠加在缓变轮廓上，也不能保留有正二次质量且幅度有界的缓变部分。

概率版本也成立。给定 $b_0<\infty,\ m_0>0$，存在 $c,\epsilon>0$ 及统一的盒长、时长阈值，使原律下
$$
 \Pr\{\overline B\le b_0,\ \overline{\int|n|dy}\ge m_0,\
             \overline{\|\nabla n\|^2}\le\epsilon\}\le e^{-cVT}.     \tag{3}
$$
反射情形事件还要求存活到窗口末尾。否则取 $\epsilon,c\downarrow0$ 的违例序列，对事件条件化，所得相对熵为 $o(VT)$，违反 (2)。这里要求初始方向在未来增量之前选定。有号路径式 (7) 正是这种方向，反射中也满足这一条件。

## 2. 真实联合律和低阶矩

有限熵表示见[有号变分](SIGNED_PATH_ZH.md)式 (5)。在受偏置的真实路径下，两边缘的附加漂移 $F_X,F_Y$ 有 $E\overline{\|F_X\|^2+\|F_Y\|^2}=o(1)$。同一新 Brownian 运动 $\widehat W$ 驱动
$$
 dA=b_A dr+\sqrt{2/V}(I-U)d\widehat W,\quad
 dC=b_C dr+\sqrt{2/V}U d\widehat W ,
$$
其中 $U=0$ 或为割线欧氏单位方向 $u=n/\|n\|$ 的一维正交投影。$b_A,b_C$ 为含附加漂移的两边缘半和、半差。反射的附加相对漂移也平行于割线，故不改 (1)。任意初值和有限熵均可先条件化、局部化再用下述一致界。

以下用 $\langle\cdot\rangle$ 表示受偏置期望、空间平均和 $[1,T]$ 上时间积分除以 $T$。有
$$
 \langle X^4+Y^4+|\nabla A|^2+|b_A|^2+|b_C|^2\rangle=O(1).
                                                                    \tag{4}
$$
核验如下。对一个边缘写 $Q=\int X^4,\ H=\int X^2|\nabla X|^2,\ Z=\|PX^3\|$。由[带限导数界](../fixed_bias/THERMAL_ZH.md)有 $\int|\nabla X|^4\le5H$。$Q$ 的漂移至多
$$
 -108H-2Z^2/9+4aZ\sqrt{5H}+4\beta Q
 +12(N/V)\int X^2+4Z\|F_X\|.
$$
因 $4a\sqrt5<2\sqrt{108\cdot2/9}$ 且 $Z^2\ge Q^{3/2}$，上界至多 $-c_1(H+Z^2+Q^{3/2})+c_2(1+\|F_X\|^2)$。期望方程由停时去极限得到，可先对确定初态用粗界 $EQ(t)+c_1 E\int_0^t(H+Z^2)\le Q(0)+c_2 E\int_0^t(1+\|F_X\|^2)$，然后用鞅二次变差 $32 Z^2/V$ 恢复等式。Jensen 与标量比较给
$EQ(1)\le C(1+ E\int_0^1\|F_X\|^2)$，具体地从 $EQ$ 中减去累计正源，对正部用 $z'\le-c_1 z^{3/2}$。再从 1 积分，即得 (4)，不需初态本身矩有限。


## 3. 真噪声让割线势的一个空间环带不能长期贴零

选实、偶、非零的光滑 Fourier 乘子 $S$，支撑在 $1/4<|k|<2/5$，卷积核记为 $\kappa(y-z)$，以 $dy$ 归一化。固定光滑乘子按物理长度的卷积核具有一致的 $L^1$ 和一阶绝对矩上界，这由欧氏 Schwartz 核周期化即得。令
$$
 Z_1=S W,\quad K_1=\kappa^2/\|\kappa\|^2,\quad
 Z_2=\|\kappa\|\, (K_1*A)/\sqrt V .
$$
$K_1$ 是非负单位积分核，带宽小于 $4/5$。由格点和 $\|\kappa\|^2/V$ 趋于严格正的有限常数。并有 $\|K_1\|^2/V$ 的上下界均为固定正数。这可由其 Fourier 系数是乘子的离散归一化自相关、在零附近统一大于 $1/2$，且全频至多为 1 得出。

取 $0\le\omega\le1$ 为 $(0,1)$ 中一个固定光滑紧支函数，下面写 $\omega=\omega(r/T)$。点值过程 $Z_j$ 的漂移绝对值、二次变差率 $\sigma_j^2$、以及 $|Z_j|$ 在该时间窗内的时空期望均为 $O(1)$。对 $Z_2$ 直接用线性滤波与 (4)。对 $Z_1$ 用 (4) 与 $W$ 的 Itô 方程，漂移是 $S$ 作用于 $2A b_A+(2/3) C b_C$ 加有界的点值噪声迹。写 $\kappa_y(z)=\kappa(y-z)$，则
$$
 \sigma_1^2(y)=\tfrac8V\|(I-U)P(\kappa_y A)\|^2+
                \tfrac8{9V}\|UP(\kappa_y C)\|^2.
$$
先对 $y$ 积分即得所需上界。

更重要的是以下两层下界。$Z_2$ 的噪声迹为
$$
 \sigma_2^2(y)=\frac{2\|\kappa\|^2}{V^2}
             \|(I-U)K_1(y-\cdot)\|^2\ge c_0-e_2(y),
 \qquad \int e_2dy\le C/V .
$$
有反射时删除的秩一项用 $\|K_1*u\|\le1$ 控制。对 $\sigma_1^2$，将 $P(\kappa_y A)$ 与带内单位方向 $\kappa_y/\|\kappa\|$ 配对，然后扣去反射项，
$$
 \sigma_1^2\ge8 Z_2^2-e_1,\qquad
 \langle e_1\rangle\le C/\sqrt V .
$$
确实 $e_1=8|S(Au)|^2/V$（无反射时为零），用 $\|u\|_4^2\le\sqrt N$ 与 (4) 即得。

对 $\sqrt{z^2+\ell^2}$ 作带 $\omega$ 的 Itô 公式，一阶导数绝对值至多 1，二阶导数在 $|z|\le\ell$ 时至少 $1/(2^{3/2}\ell)$。因此
$$
 \langle\omega\,{\bf1}_{|Z_j|\le\ell}\sigma_j^2\rangle\le C_\omega\ell
 \qquad(0<\ell\le1).
$$
先对 $Z_2$ 取 $\ell=\eta^{1/3}$，再对 $Z_1$ 取 $\ell=\eta$ 并分开 $|Z_2|\le\eta^{1/3}$，得到
$$
 \limsup \langle\omega{\bf1}_{|S W|\le\eta}\rangle
 \le C_\omega\eta^{1/3},\qquad 0<\eta\le1 .                        \tag{5}
$$
这个结论对有反射与无反射都成立。它未使用方向梯度小的假设，也没有要求真稳态密度已知。


## 4. 同一环带必须出现在实际方向中

设 $E\overline{\|\nabla n\|^2}\to0$。取实光滑低频乘子 $S_0$，等于 1 于零附近、支撑在 $|k|\le1/2$。置 $h=S n,\ m=S_0 n$。于是
$\langle h^2+(n-m)^2\rangle=o(1)$。由 (1) 有
$$
 \dot h=B h-n Z_1/6+\mathcal R,\qquad
 \langle|\mathcal R|\rangle=o(1),\qquad
 \langle|\dot m|\rangle=O(1).                                     \tag{6}
$$
确实两个乘子都在原球内，直接消去 $P$。$Kn$ 的二范数至多 $\|\nabla n\|$，主动项由 (4) 和 Cauchy 支付。$B m$ 的一范数由 $B$ 的时间平均控制。最后，乘子与方向之间的交换误差满足
$$
 \|S(Wn)-n S W\|_1
 \le\|W\|\|\nabla n\|\int|\kappa(z)|\,{\rm dist}(z,0)\,dz ,
$$
由平移差与 Cauchy 得出，故由 (4) 时间平均为 $o(1)$。

为了不要求 $B^2$ 的矩界，取 $p_\ell(z)=\ell\tanh(z/\ell)$。取任意光滑紧支函数 $\theta$，$z\theta(z)\ge0$，再令 $g(z)=z/\sqrt{1+z^2}$。对
$\omega\,p_\ell(h)\theta(m)g(Z_1)$
用乘法公式积分。$h,m$ 有限变差，且 $|p_\ell|\le\ell,\ |z p_\ell'(z)|\le C\ell$。由 (6)、$E\overline B=O(1)$、$g$ 的前两阶导数有界和第 3 节的可积性，得到
$$
 \left|\langle\omega\,p_\ell'(h)n\theta(m)Z_1g(Z_1)\rangle\right|
 \le C_\omega\ell+o(1).
$$
对每个固定 $\ell>0$，可将 $n$ 换成 $m$，再去掉 $p_\ell'(h)$，误差 $o(1)$。前者用 $\langle(n-m)^2\rangle=o(1)$ 与 $\langle Z_1^2\rangle=O(1)$，后者用 $m\theta(m)$ 有界、$p_\ell'(h)\to1$ 于均方。再令 $\ell\downarrow0$，得到
$$
 \langle\omega\,m\theta(m)Z_1g(Z_1)\rangle\to0 .
$$
被积量非负。选择 $\theta$ 使 $m\theta(m)$ 在 $d\le|m|\le D_0$ 上有正下界，用 (5) 排除 $|Z_1|\le\eta$，再令 $\eta\downarrow0$，故该幅度区间的加权测度趋零。因 $\langle m^2\rangle=O(1)$，令 $D_0\to\infty$ 和 $d\downarrow0$ 得 $\langle\omega|m|\rangle\to0$，$n$ 同样成立。时间端点可用 $\|n\|\le1$ 去掉。由此证明 (2)。

## 5. 与发散必要条件的接口

对有号最优路径，由[有号路径式 (8)](SIGNED_PATH_ZH.md)，路径熵每单位时间为 $O(1)$，所以 (2) 直接适用。对[反射割线式 (8)](LOCAL_ESCAPE_ZH.md) 的终段，也可排除违反 (3) 的子事件。确实 (3) 从任意一对初值成立，故在每个确定的候选终段上有条件上界 $e^{-cV|I|}$。如[热平衡式第 1 节](THERMAL_BALANCE_ZH.md)，全时段候选先去首个单位以取得存活概率因子 $O(\min(1,r_0))$，平均量的阈值按固定倍数放宽即可。其余候选由前一块的距离重置控制末端二矩。Cauchy 和 $|I|\ge\eta T$ 足以吸收所有固定时长指数及候选个数。

因此若有发散，方向要么持续带有有限物理波数，要么在空间平均的一范数下消失。反射版本后一种可能还受固定物理体积局域排除约束，但仍允许支撑体积发散且占总体积的比例趋零。本文未排除所有此类方向，也未由高频产生本身推断总耗散必然超过 $\beta$。

