# 原方程的逐频有号判据，只用三、四阶连通相关

[非零模谱判据](SPECTRUM_ZH.md)的优点是完全不读零模，代价是要控制隐藏场的高阶项和谱形状。这里换一个问题。若允许把目标模式与原场交叉测量，能否在任意缩窄的频带中精确量化热浴、主动驱动和非线性力的联合抵消？可以，并且只需三、四阶连通相关。以下没有慢化、自平均、标准化涨落不塌缩、谱形状或高斯逼近假设。

## 1. 原稳态中心化

保持原 M1、$0\le\beta\le.234$、充分大盒。$m=E q$，$Y=X-m$，$c=E\int Y^2$，$g=E\int|\nabla Y|^2$。平移不变性使 $EY(y)^2=c$。取任一实 Fourier 单位方向 $e$，含常量方向，波数 $k$。写
$$
 u=\langle e,Y\rangle,\quad d=9|k|^2+(m^2+c)/6-\beta,\quad
 \sigma^2=E u^2,\qquad D=1/V .
$$
由[真实热下界](../fixed_bias/CLOCK_GAP_ZH.md)，$1.04/6<d\le C$。置
$$
 N=\left\langle e,\ 
 a(|\nabla Y|^2-g)-\tfrac m6(Y^2-c)
 -\tfrac1{18}(Y^3-3cY-EY^3)\right\rangle .
$$
用原稳态均值方程，严格有
$$
       du=(-d u+N)dt+\sqrt{2D}\,dW_e .                               \tag{1}
$$
$E Y^3$ 指逐点真三阶矩。此处 $N$ 用真实的方差作减法，不是任何参考高斯测度下的投影。

令 $C(t)=E[N_t u_0]$。它正好等于
$$
 \int e(y)\left[
 a\sum_j\kappa(\partial_jY_t(y),\partial_jY_t(y),u_0)
 -\frac m6\kappa(Y_t(y),Y_t(y),u_0)
 -\frac1{18}\kappa(Y_t(y),Y_t(y),Y_t(y),u_0)
 \right]dy.                                                         \tag{2}
$$
$\kappa$ 为联合累积量。三次力的三个二阶配对全由 $3cY$ 消除。这个公式的 $u_0$ 指时间零，未限制其波数。实际相互作用的符号到最后一步才求和。

## 2. 同一频带中噪声可掩盖的最大部分

取频谱约定 $E[A_t B_0]=\int e^{i\omega t} M_{A,B}(d\omega)$，$M_A=M_{A,A}$。令
$$
 \mathcal C(d\omega)=\frac{M_{N,u}(d\omega)}{d+i\omega},\quad
 \mathcal T=\operatorname{Re}\mathcal C,\qquad
 \mathcal H(d\omega)=\frac{2D}{d^2+\omega^2}\frac{d\omega}{2\pi}.
$$
**逐频定理。** 每个 Borel 频带 $I$ 同时满足
$$
 \boxed{\quad
 |M_u-\mathcal C|(I)\le\sqrt{\mathcal H(I) M_u(I)},\qquad
 M_u(I)\le \mathcal T(I)+\frac{\mathcal H(I)}2+
       \frac{\sqrt{\mathcal H(I)^2+4\mathcal H(I)\mathcal T(I)}}2 .
 \quad}                                                             \tag{3}
$$
第一式是复测度的总变差。更直接的双边界是
$$
 \mathcal T(I)\ge-\mathcal H(I)/4,\qquad
 \left|\sqrt{M_u(I)}-\sqrt{\max(0,\mathcal T(I))}\right|
                 \le\sqrt{\mathcal H(I)} .                           \tag{4}
$$
故全频带用 $\mathcal H(\mathbb R)=D/d$，就有
$$
 \left|\sqrt{\chi_e}-\sqrt{[V\mathcal T(\mathbb R)]_+}\right|
       \le 1/\sqrt d,\qquad
 \frac{|M_u-\mathcal C|(\mathbb R)}{\sigma^2}
       \le \frac1{\sqrt{d\chi_e}} .                                  \tag{5}
$$
$\chi_e$ 发散当且仅当 $V\mathcal T(\mathbb R)$ 正向发散。该带权量可用原态中**过去的力与当前坐标**的单个实数积分计算，
$$
 \mathcal T(\mathbb R)=\int_0^\infty e^{-dr} C(-r)\,dr .
$$
相反，如果关注某一条极窄峰本身，(3) 使用该带的热功率，不需要该峰占总涨落的正比例。实际 $M_u(I)/\mathcal H(I)\to\infty$ 时，该峰上的相位偏差和归一的负部都趋零。以上各式对随体积移动的波数及频带一致。

**证明。** 在双边真稳态解上对 (1) 用确定性积分因子，写
$$
 u_t=J_t+Z_t,\qquad J_t=\int_0^\infty e^{-dr} N_{t-r}\,dr,\qquad
 Z_t=\sqrt{2D}\int_{-\infty}^t e^{-d(t-s)}\,dW_{e,s}.
$$
$Z$ 与 $J$ 共用实际热浴。滤波给 $M_{J,u}=\mathcal C$，$M_Z=\mathcal H$，因此 $M_u-\mathcal C=M_{Z,u}$。任一子带的二乘二谱矩阵半正定，在 $I$ 的任意分割上分别用此性质再用 Cauchy，即得总变差界，不用假设相互独立或涨落耗散关系。置 $x=M_u(I),\ y=\mathcal T(I),\ h=\mathcal H(I)$，则 $(x-y)^2\le hx$。解二次不等式得到 (3) 及 $y\ge-h/4$。$y\ge0$ 时除以 $\sqrt x+\sqrt y$，$y<0$ 时用 $x\le h$，得 (4)。对任意共同支配测度，谱矩阵的密度同样半正定，故相同结论也逐频几乎处处成立。

## 3. 独立核对时间方向和等时符号

等时 Itô 给 $d\sigma^2=D+C(0)$。对 $t>0$ 则是
$$
 E[u_tu_0]=e^{-dt}\frac{D+C(0)}d
            +\int_0^t e^{-d(t-s)} C(s)\,ds .                         \tag{6}
$$
所以用未来的力也可以精确复算整个协方差，包括真实噪声的等时项。因果性只在这一时间方向直接消去增量。若取 $p>0$，则
$$
 \int_0^\infty e^{-pt}E[u_tu_0]dt
  =\frac{(D+C(0))/d+\int_0^\infty e^{-pt}C(t)dt}{p+d}.
$$
这些等式与 (3) 中保留噪声交叉项的反方向计算相互校验。固定盒时钟存在时可以取 $p\downarrow0$，不和大盒交换次序。

**仍未决定的物理量。** 这里的连通量包含目标坐标，不能拿同一条等时方程把它反写成 $\sigma^2$ 后再当作独立的上界。已经排除热项在超热频带抵消同量级连通反馈的可能。式 (2) 中主动三阶、质量三阶和四阶连通量彼此的有号差仍可能是热量级，也可能更大。要判断原模型在深负质量下的移动临界点，必须用独立的真实稳态控制区分这两种情况。
