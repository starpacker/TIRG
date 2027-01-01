# 大幅反馈对长波方差的贡献

用[真实 M1](../../collective_0101/analysis/RAW_ZH.md)，$a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$，物理 Haar 概率平均，$K=-\Delta$，$P$ 为单位尖球。$D=1/V$。$L$ 投影到零模，或零模和第一壳，$H=P-L$。也允许固定的整数频标集及规范实三角基 $e_j$，物理波矢为频标除以 $R$。令
$$
 x=LX,\quad Y=HX,\quad m=Ex,\quad y=x-m,\quad
 s^2=E\|y\|^2,\quad p^2=E\|E[y\mid Y]\|^2,\quad F(Y)=L b(m+Y).
$$
$m$ 是常场（无零模时为零），由平移不变性得到。$\chi_B=Vs^2,\ P_B^{\rm snap}=Vp^2$。

**结论。** 对每个 $\epsilon>0$ 有与体积无关的 $C_\epsilon$，使充分大盒上
$$
 \boxed{\quad E[\|y\|^2\|F(Y)\|]\le\epsilon s^2+C_\epsilon ps+C_\epsilon D .\quad}  \tag{1}
$$
这容许全部方差来自稀有事件。在 $\|F\|\ge r>0$ 区域，左边至少是 $r$ 乘该区域对方差的贡献。[零模体积界](GROWTH_ZH.md)将用 (1) 消掉依赖被删坐标的稳态权。

## 1. 大力区域中的速度成本

写 $f=\|F\|$，$\mathcal L$ 为完整生成元。用[瞬时漂移证明](../gradient/GAMMA_ZH.md)的 $U=9\|\nabla X\|^2/2+Q/72$，$Q=\int X^4$。有
$$
 \mathcal L U\le C-c\|b\|^2,\qquad
 E[(1+Q)^j{\bf1}_{Q>K_0}]\le C_j e^{-cV}
$$
对固定充分大 $K_0$ 成立。第一式由该文对 $\|\partial U\|^2$ 的漂移界及 $\|b+\partial U\|^2\le C(1+Q)$ 吸收而得。在 $Q\le K_0$ 上有
$$
 f+\|\partial F\|+\|D\Delta_X F\|\le C,\quad
 \|Lb-F\|+\|Hb(X)-Hb(m+Y)\|\le C\|y\|,\quad
 \|\mathcal L F\|\le C(1+\|b\|).
$$
$\Delta_X$ 是坐标 Laplacian。尾部各项由 $V,1+Q$ 的固定多项式控制，允许固定测试常数，尾误差记为 $\delta=C e^{-cV}$，常数可变化。令 $A=E f^6$。先对 $U f^8$ 用稳态方程。$|\mathcal L f^8|\le C f^7(1+\|b\|)+CD f^6$，$\|\partial U\|\le C(1+\|b\|)$，从而
$$
 c E f^8\|b\|^2
 \le C A+C E[{\bf1}_{Q\le K_0} f^7\|b\|]+\delta
 \le C' A+(c/2) E f^8\|b\|^2+\delta .
$$
最后用 $f^7=f^4 f^3$。对 $\langle y,F f^4\rangle$ 用稳态方程，无噪声交叉迹，且 $\|\mathcal L(F f^4)\|\le C f^4(1+\|b\|)+CD f^3$。故
$$
 A\le C s\sqrt{A+\delta}+\delta,\qquad
 \boxed{ E f^6+E f^8\|b\|^2+E|\mathcal L f^8|^2\le C s^2 . }           \tag{2}
$$
这里还用了 $s^2\ge cD$，见[热平移下界](../../collective_0101/analysis/OBSERVER_ZH.md)。这一带权矩保证后面只损失 $ps$，即使 $f$ 在极少数样本上达到常数大小也成立。

## 2. 选取大幅负斑块

取物理空间非负 Schwartz 核，对应卷积 $T$ 质量为 1，Fourier 支撑紧含于开单位球，零点附近乘子为正。可用一个低频实偶 Schwartz 函数的平方归一化，再物理周期化。空间积分用 Haar 概率时核作相应归一化，其物理距离一阶矩一致有界。设 $Z(r)=-(TY)(r)$。把宏观单位环面划为固定有限个等体积小立方体 $C_i$，在物理环面上同比放大。记 $\int_i$ 为格内概率平均。

先固定足够小的 $\rho>0$。任意固定大 $M$，存在与格宽无关的 $\eta_M>0$，使对每种固定分格，除去概率至多 $C_{M,格} e^{-c_{M,格} V}$ 的事件，
$$
                    \int_i {\bf1}_{Z\ge2M}\ge\eta_M\quad\text{对至少 }1-\rho\text{ 比例的格 }i . \tag{3}
$$
证明从任意确定初值跑两单位真实时间。按[热环平移证明式 (4)](../../collective_0101/analysis/OBSERVER_ZH.md)，取移位
$w_r(z)=D\sum_k\xi(k)e^{ik\cdot(z-r)}$，$\xi\ge0$ 为固定光滑非零实偶函数，紧支撑于 $T$ 乘子为正且离原点正距离的小环内。充分大盒 $Hw_r=w_r$，$(Tw_r)(r)\ge c>0$。对任意固定 $B$，终律平移 $-Bw_r$ 相对于终律的相对熵按 $r$ 平均有常数上界，因移位的二范数平方为 $O_B(D)$ 且空间上确界一致有界。按全空间平均的 $E|Z|^2$ 也一致有界。先按 Markov 不等式保留占比至少 $1-\rho/4$ 且 $E|Z|^2$ 有统一上界的位置。再取 $B$ 足够大，按同一方式去掉占比至多 $\rho/4$ 的熵过大位置。于是至少 $1-\rho$ 比例的格各有一半以上位置在平移后 $Z\ge 2M+1$ 的概率至少 $1/2$ 且平移熵有界。二点相对熵不等式给原律下严格正的概率下界。将指标以下方 Lipschitz 斜坡代替（从 $2M$ 到 $2M+1$），格内平均对终场有固定 Lipschitz 常数。引用同一证明的有限时间热浴浓缩即得 (3)，再混合初值。没有假定各格独立。

取光滑非降函数 $\phi_M$，$z\le M$ 时为零，$0\le\phi_M\le1/M$，$0\le z^2\phi_M'(z)\le1$，$z\ge 3M/2$ 有 $\phi_M'=1/z^2$，可由平滑截断导数构造。取固定大 $l=l(M)$，令
$$
 \omega_i(r)=\frac{\exp(l\phi_M(Z(r)))}{\int_i\exp(l\phi_M(Z))},\qquad
 g_j(Y)=\sum_i |C_i|\,e_j(r_i)\,l^{-1}\log\int_i\exp(l\phi_M(Z(r))) .
                                                                    \tag{4}
$$
$r_i$ 是格中心，$|C_i|$ 是整盒占比。于是 $\|g\|\le C/M$，$C$ 与 $M$ 无关。由 (3) 和 $\phi_M(2M)-\phi_M(3M/2)=1/(6M)$，可令满足 (3) 的每个格中 $\omega_i$ 在 $Z\ge3M/2$ 上的质量至少 $1/2$。所有 $\omega_i$ 的上界至多 $e^{l/M}$，与体积无关。

## 3. 从真实漂移变化中得到正号

令 $W=Hb(X)-Hb(m+Y)$。在 $Q\le K_0$ 及 (3) 上，先取 $M$ 足够大，再按 $l$ 选格足够小，最后取 $R$ 充分大，有
$$
                 \langle y,\partial_Y g[W]\rangle\ge c_* \|y\|^2      \tag{5}
$$
且 $c_*>0$ 与 $M$ 无关。直接展开，记 $B=Y+m$，
$$
 -TW=T\left(\frac{y B^2}{6}+\frac{y^2 B}{6}+\frac{y^3}{18}
          -2a\nabla Y\cdot\nabla y-a|\nabla y|^2\right)+E_L .
$$
线性项在 $H$ 下消失，$TP=T$，扣除低频投影的 $E_L$ 上确界至多 $C\|y\|$，因括号的一范数有此界。由于 $\|\nabla y\|_\infty\le C\|y\|/R$，卷积内的 $y$ 可用取值点 $y(r)$ 替换，所得一范数误差至多 $C\|y\|/R$，用核的一阶矩即可。梯度项同阶。对 $T B=m-Z$ 用 Jensen，故在 $Z\ge M$ 时
$$
 -TW=y(r) B_*(r)+E_L+E_R,\qquad
 B_*=\tfrac16 T B^2+\tfrac16 y(r)(m-Z)+y(r)^2/18\ \ge Z^2/12 ,
 \qquad \|E_R\|_1\le C\|y\|/R .
$$
由 (4)，左侧为 $\sum_i |C_i| y(r_i)\int_i\omega_i\phi_M'(Z)(-TW)$。先将主项内的 $y(r)$ 也换成 $y(r_i)$，再用下界，避免异号问题。由于 $\|B_*\|_1\le C$，换点代价及 $E_R$ 合计至多 $C_M(h+1/R)\|y\|^2$，$h$ 为宏观格径。$E_L$ 的代价至多 $C\|y\|^2/M^2$，因为每格权质量为 1。主项在每格非负，在 (3) 的格至少给 $|C_i|y(r_i)^2/24$。全格中心平方和（按体积加权）为 $\|y\|^2+O(h)\|y\|^2$，去掉例外格损失至多 $C\rho\|y\|^2$。按 $\rho,M,l,h,R$ 的次序选参数即得 (5)，单零模时一格就够。

## 4. 对同一帧作稳态检验

设 $\mathcal L_m$ 对 $Y$ 的漂移为 $Hb(m+Y)$，扩散仍为 $D$。在 $Q\le K_0$ 上，
$$
 \|\partial g\|+\|\mathcal L_m g\|\le C_M .
$$
在 (4) 中一阶导数沿 $u$ 带来 $-THu$ 的加权平均，故有二范数算子界。其代表向量空间上确界也有界，因为卷积一范数有界而 $L$ 仅有限秩。因此配对三次漂移只需场的三矩。二阶导数涉及 $\phi_M''$ 项和 $l$ 倍加权协方差，每个单位方向上有界，乘 $D$ 求迹仍有界。这里 $C_M$ 可包含已经固定的格宽。

用 $\mathcal L$ 测试 $\langle y,g(Y)\rangle f^8$。由于两组 Brownian 正交，有
$$
 \begin{aligned}
 E f^8\langle y,\partial g[W]\rangle
 ={}&-E f^8\langle Lb,g\rangle-E f^8\langle y,\mathcal L_m g\rangle\\
    &-E\langle y,g\rangle\mathcal L f^8-2D E\langle y,\partial g\,\partial f^8\rangle .
 \end{aligned}
$$
右边第一、三项合计绝对值至多 $C s^2/M+\delta$，由 $\|g\|\le C/M$、(2) 及 $Lb=F+O(\|y\|)$ 得到，$C$ 与 $M$ 无关。第二项可先给定 $Y$，由 (2) 和上段至多 $C_M ps$。最后一项至多 $C_M D$。例外事件由 (3) 和矩界处理，故 (5) 给
$$
 E\|y\|^2 f^8\le C s^2/M+C_M(ps+D) .
$$
先用 $f\le\epsilon/2+(2/\epsilon)^7 f^8$，再取 $M$ 足够大，即证 (1)。所有测试在每个有限盒都可先加截断，再由多项式矩去掉。以上只把有固定振幅的真实局部斑块作为测试，没将极端尾部拟合成分布律。
