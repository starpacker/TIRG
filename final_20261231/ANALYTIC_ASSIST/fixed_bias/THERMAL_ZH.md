# 固定负质量全窗的逐时热梯度下界与零模中心条件下界

**主结论。** 原 M1、尖球、零外场、$a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$。记 $V=R^3,D=1/V,\ K=-\Delta$，空间归一化，$G(X)=\int|\nabla X|^2$。存在 $T_0,R_0,c>0$，使 $R\ge R_0$、$t\ge T_0$ 下对任意完整初态 x 有
$$
 E_x G(X_t)>.3459,\qquad
 \Pr_x(G(X_t)\le .345)\le e^{-cV}.                              \tag{1}
$$
这是一致的**单时刻**估计。对实际稳态亦成立。它不需要正规慢分支、典型窗口转移或极限密度。未对物理场做新积分。

在任何 $s^2={\rm Var}_\mu q\to0$ 的候选族上，$q=\int X,m=Eq$，还存在固定 $\eta>0$，使
$$
 \operatorname*{ess\,inf}_{|q-m|\le\eta}E[G\mid q]\ge .345-o(1).    \tag{2}
$$
若再有 $E(q-m)^4=o(s^2)$，实际 Stein 核 k 满足
$$
 \liminf E[G k(q)]/s^2\ge .345,\qquad
 \liminf E[\Lambda k(q)]/s^2\ge 6.008796 .                         \tag{3}
$$
$\Lambda$ 是 [正交 Ward](ORTHOGONAL_WARD_ZH.md) 式 (1)。与原 R113 不同，(3) 无需假设 $E_f L\|X\|^2=o(1)$、正规极限密度存在、密度局部一致收敛或加权 $G_f$ 已有正下界。第二项使用正交形变的相应反馈。它没有自动给原 $\Omega$ 的同值下界。

## 1. 两个闭合的一致上界

记 $Z=\|X\|^2$、$Q=\int X^4$、$Y=9G/2+Q/72$，$h=\partial Y=9KX+PX^3/18$，$A=P|\nabla X|^2$。真实漂移为 $-h+\beta X+a A$。以下 $E=E_x$。设质量固定在小区间 $[l,r]$，已有对所有充分大盒和充分长时间 $EG\ge g$。从 $g=0$ 开始。

空间分部给 $2\int X|\nabla X|^2=\langle X^2-Z,KX\rangle$，故
$$
 a\int X|\nabla X|^2
 \le (Q-Z^2)/18+(9a^2/8)G .
$$
对 $Z$ 的 Itô 方程给
$$
 \tfrac12(EZ)'\le 4.19-(9-9a^2/8)g+r EZ-(EZ)^2/18,              \tag{4}
$$
用 $N/V\to4\pi/3<4.19$。选该二次式正根上方的 $z$，就有足够晚时 $EZ\le z$，等待时间不依赖盒长或初态。

另由 [带限导数估计](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 式 (6)
$$
 \|A\|^2\le\int|\nabla X|^4\le 5\int X^2|\nabla X|^2
 \le \tfrac56\|h\|^2.
$$
最后一步用 $\|u+v\|^2\ge4\langle u,v\rangle$，取 $u=9KX,v=PX^3/18$。直接看常数，对单位方向一维导数记为撇号。$3\int(X' X'')^2=-\int (X')^3X'''\le\int (X')^4$，其中方向二阶导的四范数算子界是 1。故 $\int(X')^4=-3\int X(X')^2X''\le3\int X^2(X')^2$，对方向平均即得 5。

写 $y=EY,\ b=EZ,\ h_1=E\langle h,X\rangle=2y+EQ/36$。$a\sqrt{5/6}<.285$，$\|h\|^2$ 的期望至少 $h_1^2/b$，$9D\,{\rm tr}K\to 9(4\pi/5)<22.68$。故
$$
 y'\le -.715 h_1^2/b+r h_1+22.68+.7b .
$$
令 $U>z^2/24$ 且 $4\cdot.715 U/z>r$。当 $y\ge U$ 时，先以 $2y+b^2/36$ 代替 $h_1$ 取得上界，再将 b 换成 z。后一替换成立，因为 $(2y+b^2/36)^2/b$ 在 $b^2<24y$ 时递减。选取 U 使
$$
 -.715(2U+z^2/36)^2/z+r(2U+z^2/36)+22.68+.7z<0.
$$
于是 $y\ge U$ 时导数严格负且有统一负余量。[R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 在正时间后给 y 的统一上界，故再等一段固定时间，有
$$
 EZ\le z,\quad EQ\le Q_*=72U-324g,\quad EG\le G_*=2U/9 .       \tag{5}
$$

## 2. 从动力学上界反推每个终时的热梯度

在 (5) 生效后再等待长度 L。在任一此后终点 $t$，用 [终端平移](BIAS_ZH.md) 第 2 节的真实 $Z_i$，每壳选 $d,\omega>0,\ \omega>.234$。此处不作时间平均。因为整个末窗内 (5) 有效，$\theta'\ge\omega\theta$，取 $k=|k_{\rm phys}|^2$，$\theta'+(9k-\beta)\theta$ 为正且至多 $\theta'+(9k-l)\theta$。按同波数球壳求和的 Itô 二矩上界在 $L\to\infty$ 时为
$$
 I(k)=\frac{(\omega+9k-l)^2+(\omega+9k-l)z/3+Q_*/36+4a^2 kG_*/3}{4\omega}.
$$
这里上界的 $L$ 极限指 $\int\theta'^2,\int\theta'\theta,\int\theta^2$ 等确定系数的极限。无需真实终态矩收敛，更没有把任意时刻等同稳态。以 $E Z_i X_i=1$ 配方，得每个充分晚时刻
$$
 EG \ \ge\ 4\pi\int_0^1 r_0^4[2d-d^2 I(r_0^2)]dr_0-o(1).       \tag{6}
$$
余量来自有限 L 与格点逼近。仅有有限组率与壳，可统一地先选 L 再取足够大的 R。严格较小的有理下界遂成为下一轮 g。

[check_thermal.py](check_thermal.py) 等分质量为 12 闭区间，依次做五轮。每轮用 40 个等半径壳，在中点处取
$$
 \omega=\left\lfloor\sqrt{(9k-l)^2+(9k-l)z/3+Q_*/36+4a^2kG_*/3}\right\rfloor_6,\quad
 d=\left\lfloor2/(\omega+9k-l+z/6)\right\rfloor_6 .
$$
下标 6 为向下截到六位小数，只用作选择测试函数。程序核验所有根的方向与符号，并按 $r_0^4,r_0^6,r_0^8$ 的有理积分计算整壳，逐项向下取整。最坏是最后一段，五轮得
$.30972,\ .34018,\ .34496,\ .34577,\ .34591$。各步严格预留了有限时与格点逼近余量，得到 (1) 的第一式。

## 3. 体积速度与零模条件化

前一式对所有初态在同一个固定长时 $T_0$ 成立。真实切向共同度量给 Brownian Cameron–Martin 路径上
$\sqrt{G(X_{T_0})}=\|K^{1/2} X_{T_0}\|$ 的 Lipschitz 常数至多 $C_{T_0}/\sqrt V$，见 [标量半群证明](ENERGY_ZH.md)。其方差至多 $C_{T_0}^2/V$，故均值至少 $\sqrt{.3459-C_{T_0}^2/V}$。高斯下尾给 (1) 第二式在 $T_0$ 成立。任意更长时间仅对最后 $T_0$ 作条件化。这个顺序避免把全程指数增长的常数塞进概率界。

由 [零模密度估计](STEIN_TAIL_ZH.md)，$-V^{-1}\log p(q)$ 在每个固定紧区间有统一 Lipschitz 界，且 $E S_0^2\le CV$，$S_0$ 为全态密度的常量方向得分。$s\to0$ 时，$[m-2s,m+2s]$ 内存在一点 $p\ge3/(16s)$。由于 m 一致有界，选体积无关的小 $\eta$，对足够大的 R 及 $|q-m|\le\eta$ 有 $p(q)\ge e^{-cV/4}$。另一方面，坏事件 $G\le.345$ 与常数方向无关，在全态密度中沿它分部，得坏事件的边缘密度上确界至多
$\sqrt{E S_0^2\,\Pr(G\le.345)}\le C\sqrt V e^{-cV/2}$。相除即得 (2)。

最后 $E[k\mathbf1_{|q-m|>\eta}]\le E[(q-m)^2\mathbf1_{|q-m|>\eta}]\le\eta^{-2}E(q-m)^4$，第一步由 Stein 尾积分。$Ek=s^2$，且 (1) 的平方配方给 $\Lambda\ge17.4168 G$，从而得到 (3)。若只知道 $s\to0$ 而标准化方差可能逃到固定距离以外，保留 (2)，全局使用 [直接主动载荷](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 的非显式正数。

结论不约束电流记忆和高分量反馈的符号。时刻、盒长和大偏差率的数值阈值仍未估出，不对 R3 工程盒外推。
