# 无对数的原轨道时间模和长波体积幂

**定理。** 在原三维 M1、真实稳态、零外场、$a=.18\sqrt3$、原半径 1 尖球和整个 $0\le\beta\le .234$，写 $X_t$ 为原场，$b_t=b(X_t)$，$V=R^3$，$D=1/V$，空间积分为概率 Haar。对每个 $0<t\le1$ 有
$$
 \boxed{\quad
 E\|X b(X)\|^2\le C,\qquad E\|b_t-b_0\|^2\le Ct,\qquad
 E\|X_t-X_0\|_4^4\le Ct^2 .
 \quad}                                                             \tag{1}
$$
沿用[交叉稳态式](GAMMA_ZH.md)的固定长波块 $x=LX$、$Y=HX$、$F(Y)=Lb(Ex+Y)$，记 $P_*=P_B^{\rm snap}$。则
$$
 \Gamma_B+V E\|Lb\|^2+V E\|F\|^2
                 \le C(\chi_B+V^{2/5}P_*^{3/5}).                    \tag{2}
$$
对于两深点 $\beta=.15625,.234$ 的零模单独删除，以及 $\beta=.15625$ 的零模连同第一壳七维实块同时删除，
$$
 \boxed{\quad \Delta_B\le C\chi_B\le C'(1+V^{1/5}P_*^{4/5}).\quad}     \tag{3}
$$
这把[单因子导数方法](KINETIC_ZH.md)的双对数去掉。核心是保留两条物理导数的乘积，用复圆上的调和测度做双线性配对，再用四次势中带初态场权的位移平方。式 (3) 的右端仍含单帧预测量，没有给出其本身的次体积界。

## 1. 两个物理导数的有号配对

若 $X,f$ 是任意实带内场，$\partial_j$ 为某一物理坐标导数，则
$$
              \int |X|\,|\partial_j f|^2\le C\|f\|\,\|X f\| .      \tag{4}
$$
证明先在一条坐标线上复延拓，固定实坐标 $y$，写 $h(z)=f(y+z)$，$k(z)=X(y+z)$，其余坐标不变。令
$$
 A(y)=\max_{|z|\le1}|h(z)|,\qquad B(y)=\max_{|z|\le1}|h(z) k(z)|.
$$
下证 $|k(0)|\,|h'(0)|^2\le 9 A(y) B(y)$。若左端为零可直接跳过。由 Cauchy 公式，取 $|z_0|=1/3$ 使 $|h(z_0)|\ge |h'(0)|/3$。在单位圆的归一角测度上，$z_0$ 的 Poisson 核至少为 $1/2$。因 $\log(|h|/A)\le0$ 且为次调和函数，
$$
 \log\frac{|h'(0)|}{3 A}
    \le \log\frac{|h(z_0)|}{A}
    \le \frac12\fint_{|z|=1}\log\frac{|h(z)|}{A} .
$$
故圆均值 $\fint\log|h|\ge2\log(|h'(0)|/3)-\log A$。加上 $\log|k(0)|\le\fint\log|k|$ 并用 $\fint\log|hk|\le\log B$ 即得。边界零点可先在对数内加正小量分别对 $|h|,|k|$ 正则化，再用单调极限。非零解析函数在紧圆上的有限重零点对数可积。

$\|A\|\le C\|f\|$ 和 $\|B\|\le C\|X f\|$ 是固定物理带宽下的再现估计。取 Fourier 符号在 $[-2,2]$ 恒为 1、支撑于 $[-3,3]$ 的光滑函数。逆变换在 $|\operatorname{Im}z|\le1$ 上由 $C(1+|\operatorname{Re}z|)^{-2}$ 控制。把一维场作周期延拓后在欧氏直线上卷积，可同时再现 $h$ 与 $hk$ 的复值，取盘内上确界仍受同一可积核控制。沿直线用 Minkowski，再对其余坐标积分。于是 $9\int AB\le C\|f\|\|Xf\|$，即证 (4)。

令 $K=-\Delta$，另取实带内 $z$。空间分部、(4) 及 Cauchy 给出
$$
 \begin{aligned}
 \left|\int f\nabla X\cdot\nabla z\right|
 &\le |\langle X f,Kz\rangle|+
            \left|\int X \nabla f\cdot\nabla z\right|\\
 &\le C\big(\|X f\|\,\|z\|+\|f\|\,\|X z\|\big).
 \end{aligned}                                                       \tag{5}
$$
第二项先得两项乘积的平方根，再用算术几何均值。所有未注明指数的空间范数均为二范数。没有断言 $\|f\nabla X\|$ 也有相同的无对数界。

## 2. 对未改度量的真实漂移做稳态检验

令 $J=Db(X)$，$Q=\int X^4$。已知[真实漂移二矩](GAMMA_ZH.md)一致有界，且 $D E\|J\|_{\rm HS}^2+E\|D\Delta_X b\|^2\le C$，由实带内基逐点平方和与原场四矩得出。对 $\|b\|^2/2$ 应用稳态方程，得
$$
 E\langle b,J b\rangle=-D E(\|J\|_{\rm HS}^2+\langle b,\Delta_X b\rangle).
$$
右边有界，而
$$
 \langle b,J b\rangle=\beta\|b\|^2-9\|\nabla b\|^2-\|Xb\|^2/6
                   +2a\int b\nabla X\cdot\nabla b .
$$
由 (5)，末项绝对值至多 $C\|X b\|\|b\|$。用 Young 吸收即得 $E\|Xb\|^2\le C$。这里允许每个有限盒先用原场的多项式矩作截断。这个估计专用于真实漂移，未把任意方向的耗散换成未改度量。

## 3. 在同一热轨道中保留带初态权的四次势余项

令 $U(X)=9\|\nabla X\|^2/2+Q/72$，$A=\partial_X U$，$B(X)=\beta X+aP|\nabla X|^2$，$b=B-A$。记
$$
 N_t=\sqrt{2D}\,W_t,\quad z_t=\int_0^t b_sds,\quad
 X_t-X_0=N_t+z_t,\quad d(t)=E\|b_t-b_0\|^2,\quad D_t=\int_0^t d(r)dr ,
$$
$$
 Z(t)=E\|z_t\|_4^4,\qquad T(t)=E\|X_0 z_t\|^2.
$$
$W_t$ 是从 0 开始、独立于初态的原标准 Brownian 运动。四次幂展开有
$$
 (w+u)^4-w^4-4w^3 u\ge c(w^2u^2+u^4)
$$
其中 $c>0$，因 $6 w^2+4wu+u^2$ 正定。沿用[真实热轨道第 2 节](../hidden/TIME_ZH.md)，先取 $w=X_0+N_t,u=z_t$。此时还可利用
$$
 E\|w z_t\|^2\ge T(t)/2-E\|N_t z_t\|^2
              \ge T(t)/2-Ct\sqrt{Z(t)} .
$$
这里 $E\|N_t\|_4^4\le Ct^2$。故可保留 $c'(T(t)+Z(t))$，仅多损失 $Ct^2$。

写 $R(t)=E[U(X_t)-U(X_0)-\langle A(X_0),X_t-X_0\rangle]$ 与 $J_0=D E\Delta_X U$。在 $X_0$ 上先加 $N_t$，独立性给出一次、三次项均值为零，二次项是 $t J_0$，四次项非负。交叉项 $E\langle A(X_0+N_t)-A(X_0),z_t\rangle$ 由[热项余量第 3 节](../hidden/METRIC_ZH.md)至多损失 $D_t/8+Ct^2$。确实 $z_t=t b_0+(z_t-t b_0)$，第一部分在给定初态后用条件平均 $O(t)X_0$，第二部分用 $E\|z_t-t b_0\|^2\le t D_t$ 与 $E\|A(X_0+N_t)-A(X_0)\|^2\le Ct$。于是
$$
 R(t)\ge t J_0+c'(T(t)+Z(t))-D_t/8-Ct^2 .
$$
又 $E\langle A,b\rangle=-J_0$，由平稳性得到
$$
 D_t/2=tJ_0-R(t)+\int_0^t E\langle B(X_r)-B(X_0),b_r\rangle dr .
$$
二次热项完全抵消。

令 $\delta B_r=B(X_r)-B(X_0)$。带内物理梯度的四范数界与四矩给 $E\|\delta B_r\|^2\le C(r+\sqrt{Z(r)})$，故与 $b_r-b_0$ 的配对至多 $d(r)/8+C(r+\sqrt{Z(r)})$。与 $b_0$ 的配对展开为
$$
 E\left[\beta\langle b_0,z_r\rangle
       +2a\int b_0\nabla X_0\cdot\nabla z_r
       +a\int b_0|\nabla(X_r-X_0)|^2\right].
$$
线性噪声项由条件平均消去。中项用 (5) 和第 2 节，期望绝对值至多
$C(r+\sqrt{T(r)})$，因为 $E\|z_r\|^2\le Cr^2$。其余项至多 $C(r+\sqrt{Z(r)})$。代回可得
$$
 D_t+T(t)+Z(t)\le Ct^2+Ct\sup_{r\le t}\sqrt{T(r)+Z(r)} .
$$
对左侧先取时间上确界，用 Young 吸收，得到 $D_t+T(t)+Z(t)\le Ct^2$。由平稳性 $d(t)\le4D_t/t$，故 (1) 成立。

## 4. 转回单帧预测与方向增量

按[热轨道第 3 节](../hidden/TIME_ZH.md)，(1) 给
$E\|\mathcal L F(X_t)-\mathcal L F(X_0)\|^2\le Ct$。记 $u_*=\|F\|_{L^2(\mu)}$，$s^2=\chi_B/V$，$p^2=P_*/V$。由真实半群 $P_t F-F=\int_0^t P_r\mathcal L F\,dr$ 和条件 Jensen，
$$
 \|\mathcal L F\|_{L^2(\mu)}
       \le 2u_*/t+C\sqrt t\le C' u_*^{1/3}
$$
其中取 $t=\min(1,u_*^{2/3})$，若 $u_*=0$ 则令 $t\downarrow0$。代入[交叉稳态式 (2)](GAMMA_ZH.md)，
$$
 u_*^2\le C(s^2+p u_*^{1/3})\le u_*^2/2+C'(s^2+p^{6/5}) .
$$
于是 $V u_*^2\le C(\chi_B+V^{2/5}P_*^{3/5})$，即得 (2)。在[零模去权式 (2)](../analysis/GROWTH_ZH.md)或[第一深点七模去权式](../phases/SEVEN_ZH.md)的适用范围，
$$
 s^2\le C(p u_*+p s+D)\le s^2/2+C'(D+p^{8/5}) .
$$
乘 $V$ 并用原始双帧的方向增量界即得 (3)。

[核验脚本](check_nolog.py)检查圆上常数、四次势余项、漂移配对及体积幂。该文没有作物理积分。
