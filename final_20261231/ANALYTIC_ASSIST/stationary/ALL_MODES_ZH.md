# 全实 Fourier 模的单快照双向等价

原 M1，固定驱动，零外场，$0\le\beta\le.234$，实际尖球与原稳态，$D=1/V$。本篇把[零模的双向判定](SNAPSHOT_ZH.md)推广到**每个保留的实 Fourier 坐标**，包括最低非零壳，不要求慢化或归一化矩条件。一个难点是非零模的回复率随状态和所取相位改变，即使相位平均为正，也不能先作平均再跟踪真正的振幅。下面用三个角谐波消掉这个区别，且不需要假设相位转动很慢。

给定 $0<|k|\le1$，$e=e_\theta=\sqrt2\cos(k\cdot y-\theta)$，定义
$$
 u=\langle X,e\rangle,\quad Y=X-ue,\quad
 B_e(X)=a\!\int e|\nabla Y|^2-\frac1{18}\int eY^3,\quad
 \mathcal B_{e,h}(Y)=\frac1h\int_0^h e^{-(h-t)}(P_tB_e)(Y)\,dt.
$$
$P_t$ 从删去该坐标的初态出发，随后按原方程运行全部坐标。只在初态删除，仍然使用真实稳态的 $Y$ 边缘。同频率正交实方向仍在 $Y$ 中。

**定理。** 对任意固定 $h>0$，充分大盒一致有
$$
 \chi_e=V E u^2\ \asymp_h\ 1+V E\left|
    h^{-1}\int_0^h e^{-(h-t)} B_e(X_t)dt\right|^2.                  \tag{1}
$$
存在不随波数、相位、盒长和质量改变的 $h_0>0$，对每个固定 $0<h\le h_0$，
$$
 \boxed{\quad \chi_e\ \asymp_h\
                 1+V\operatorname{Var}_\mu\mathcal B_{e,h}(Y).\quad} \tag{2}
$$
$u$ 与 $B_e$ 的均值均为零，因平移半个相位保持原稳态。零模用[其单独公式](SNAPSHOT_ZH.md)选锚点。等价式中的常数与 $V,k,\theta,\beta$ 无关。

## 1. 真实反馈的角谐波

按[相位分解](../new_normal/PAIR_ZH.md)，令 $z=(u_0,u_{\pi/2})$ 为两实坐标，$n_\theta=(\cos\theta,\sin\theta)$，$b_z$ 为实际二元漂移，$Z=\|X\|^2$。用方括号表示角平均，记 $B(\theta)=B_{e_\theta}(X)$，
$$
 B(\theta)=n_\theta\cdot b_z+(d_*+h_\theta)n_\theta\cdot z,\qquad
 d_*=9|k|^2-\beta+(2Z-|z|^2)/12 .
$$
这里 $h_\theta$ 只有二次和四次角谐波，$|h_\theta|+|d_*|\le C(1+Z)$。由同一篇的真实长窗估计，有 $H=H_k(X)$ 满足
$$
 1/4\le H\le C,\quad \|\partial H\|\le C,\quad
 (\mathcal L-2d_*)H\le-1/3,\qquad |\mathcal L H|\le C(1+Z).          \tag{3}
$$
末式用该文正权的原定义，$(\mathcal L-2d_*)H=S_T1-1-d_*/2$，$S_T1\le e^{2\beta T}$，$T$ 一致固定。

令 $M=2[h_\theta n_\theta n_\theta^\top]$，$B^{[1]}=2[n_\theta B(\theta)]$。真实二元方程为
$$
 dz=(-(d_* I+M)z+B^{[1]})dt+\sqrt{2D}\,dW_z .
$$
对任意 $v\in\mathbb R^2$，置 $r=|v|,\ \alpha=\arg v$，
$$
 T(v,\theta)=2r\big(\cos(3(\theta-\alpha))-\cos(5(\theta-\alpha))\big),
 \qquad T(0,\theta)=0 .
$$
有关键逐态恒等式
$$
               v\cdot M v=[T(v,\theta)h_\theta n_\theta\cdot v].     \tag{4}
$$
确实转角后 $2(\cos3x-\cos5x)\cos x=\cos2x-\cos6x$，而 $2\cos^2 x=1+\cos2x$。$h$ 无零次与六次项。$T$ 对 $v$ 一致 Lipschitz，只有三次、五次角谐波。

## 2. 从力中剥离时间导数，避免微分真实振幅的相位

在双边稳态上置
$$
 J_t(\theta)=\int_{-\infty}^t e^{-(t-s)} B_{e_\theta}(X_s)ds,\qquad
 j=2[n_\theta J(\theta)],\quad w=z-j,\quad L^2=E[J(\theta)^2].
$$
最后的方括号取角平均，故 $L^2=E J(0)^2$。$J$ 是有限变差过程，$\dot J=B-J$。因此
$$
 dw=\eta\,dt+\sqrt{2D}\,dW_z,\qquad
 \eta=-(d_* I+M)w+(I-d_* I-M)j .                                  \tag{5}
$$
这一步使 $\eta$ 不含未滤波的大力。记 $\|\,\cdot\,\|_2$ 为概率二范数。$E|j|^2\le 2 L^2$。按[零模证明的指数尾](SNAPSHOT_ZH.md)和 $|B_e|\le C(1+\int X^4)$，$z,w,J$ 有一致的各固定阶矩。对 $Z$ 按固定大阈值分割，故
$$
 \|\eta\|_2\le C(\|w\|_2+L+\sqrt D),\qquad
 \|(1+Z)j\|_2\le C(L+\sqrt D)
$$
且相同技巧适用于 $(1+Z)w$。由 (3)、(5) 对 $H|w|^2$ 应用真实平稳 Itô 公式，有
$$
 \tfrac13 E|w|^2\le -2 E H w\cdot M w
        + C\|w\|_2(L+\sqrt D)+CD .                                  \tag{6}
$$
包含 $4D E\partial_z H\cdot w$ 的共同噪声修正已计入。

由 (4)，$w\cdot M w=[T(w,\theta)B(\theta)]-[T(w,\theta)h_\theta n_\theta\cdot j]$，因为一次谐波与 $T$ 正交。第二项乘 $H$ 后的期望至多 $C\|w\|_2(L+\sqrt D)$。第一项不能用未滤波的 $B$ 的绝对值估计。只在 $w$ 变量把 $T$ 卷积一个尺度 $\sqrt D$ 的平滑概率核，得 $T_D$。仍只有三次、五次角谐波，且
$$
 |T_D-T|\le C\sqrt D,\qquad |\partial T_D|\le C,\qquad
 |\partial^2 T_D|\le C/\sqrt D .
$$
因 $[ (T_D-T) B]=[(T_D-T)h_\theta n_\theta\cdot z]$，这个替换在期望中的代价至多 $C\sqrt D(\|w\|_2+L+\sqrt D)$。对 $H T_D(w,\theta)$ 记沿 (5) 的真实漂移为 $A_D(\theta)$，则
$$
 |A_D|\le C\big((1+Z)(|w|+\sqrt D)+|\eta|+\sqrt D\big).
$$
用 (3)、二元扩散的 $D\Delta_w$ 及 $2D\partial_z H\cdot\partial_w T_D$ 即得。对 $H T_D J$ 作平稳分部，$J$ 无二次变差，于是
$$
 E[H T_D B]=E[(H T_D-A_D)J],\qquad
 |E[H T_D B]|\le C(\|w\|_2+L+\sqrt D)L .
$$
所有等式均可先在固定有限盒停时再用矩界。代回 (6) 及 Young 得 $E|w|^2\le C(L^2+D)$，故 $E|z|^2\le C(L^2+D)$。没有把随场转动的相位移到时间积分之外。

## 3. 反向界与快照

反向直接写单坐标 $du=(-d_eu+B_e)dt+\sqrt{2D}\,dW_e$，$d_e=d_*+h_\theta$。$u-J(\theta)$ 的漂移为 $-(u-J(\theta))+(1-d_e)u$。平稳平方公式及指数尾给 $L^2\le C(Eu^2+D)$。另一方面 $\chi_e\ge c>0$，因为真实终端平移得分只需 $E\|Db(X)e\|^2\le C$，由 $e,\nabla e$ 一致有界和四矩即可。从
$$
 \int_0^h e^{-(h-t)} B_e(X_t)dt=J_h(\theta)-e^{-h}J_0(\theta)
$$
和三角及反三角不等式得到 (1)，且 $0<h\le1$ 时由右边的归一时间积分控制 $\sqrt{Eu^2}$ 的常数可以统一。

[零模证明第 3 节](SNAPSHOT_ZH.md)的最后两步逐字所需的估计为
$$
 \|\partial B_e\|+\|Db(X)e\|\le C(1+\sqrt{\textstyle\int X^4}),
 \qquad \partial B_e\cdot e=0 .
$$
此处主动项求导用带限的梯度在二范数中范数至多 1，三次项用 $\|e\|_\infty\le\sqrt2$ 和 $\|Y\|_4\le C\|X\|_4$。初始割线 $X-\lambda u e$，$0\le\lambda\le1$，也有相同的四范数界。令 $I_h$ 为 (1) 内的归一积分，则该节半群鞅与割线导数法直接给出
$$
 \|I_h-E[I_h\mid X_0]\|_2\le C\sqrt{Dh},\qquad
 \|E[I_h\mid X_0]-\mathcal B_{e,h}(Y_0)\|_2
       \le C h(\|u\|_2+\sqrt D).
$$
先中心化再取充分小的固定 $h$ 吸收 $C h\|u\|_2$ 即得 (2)。

**判定边界。** 若第一壳与零模一起发散，它们分别可在删去各自坐标的单份快照上检出。这里每次只删一个实坐标，剩余场可以共享同一集体涨落。互相依赖的这些力是否有热尺度以外的静态分量仍未判定。
