# 真实条件转移下的全阶有限多项式展开

沿用 [TENSOR_ZH](TENSOR_ZH.md) 的原固定驱动、质量窗及两类响应。将响应除以其二范数，记为 U，故 $E_\mu\|U\|^2=1$。从 $x\sim\mu$ 出发，令 $Y=X_h$，$0<h\le1$，$z=E_xY$，$m=E_xU(Y)$，$W=E_x\partial U(Y)$。内积或方差可取时间 Hilbert 空间值。$\partial$ 为场坐标微分。外部平均 E 包含初态和转移。

**结论。** 存在仅由真实条件矩及条件平均导数决定的随机多项式 $P_{n-1,x}(Y)$，次数至多 $n-1$，对所有 $n\ge1$ 有
$$
 E\int (1+Y^2+z^2+|\nabla Y|^2+|\nabla z|^2)
    |U(Y)-P_{n-1,x}(Y)|^2
 \le C(Ch)^n(n!)^{3/2}.                                     \tag{1}
$$
因此小 h 时取 $n=\lfloor c h^{-2/3}\rfloor$ 可将右边压到 $C e^{-c' h^{-2/3}}$。这里有限多项式可以随 x 改变，结论是对稳态初态平均的误差。没有假设真实创新为 Gaussian，也不要求对固定 h 令 n 趋于无穷时右边趋零。

## 1. 条件 Appell 多项式

对给定 x，以场坐标变量 t 为形式参数，定义对称张量 $A_j$，
$$
 \frac{\exp\langle t,Y\rangle}{E_x\exp\langle t,Y\rangle}
 = \sum_{j\ge0}\frac1{j!} A_j(Y):t^{\otimes j}.
$$
只用零点的有限阶系数。真实条件矩由转移浓缩或正时间矩给出。$A_0=1$，$A_1=Y-z$，$A_2=(Y-z)^{\otimes2}-\operatorname{Cov}_x Y$。$j\ge1$ 时 $E_x A_j=0$，每次 Y 导数把一个槽换成导数方向并乘相应下降阶乘。取
$$
 P_{n-1,x}(Y)=\sum_{j=0}^{n-1}\frac{(E_x\partial^j U(Y)):A_j(Y)}{j!}.
$$
由此余项 $R_n=U-P_{n-1,x}$ 满足
$E_x\partial^i R_n=0$ 对 $0\le i<n$ 成立，$\partial^n R_n=\partial^n U$。不声称这些条件多项式在真实分布下彼此正交。

转移 Poincaré 常数 $ChD$，$D=1/V$。对 $0\le i\le n$ 逐阶使用，得到逐位置
$$
 E_x|\partial^i R_n|^2\le (ChD)^{n-i} E_x|\partial^n U|^2 .
$$
取 $i=0$ 并乘 $1+z^2$。由 $z^2\le2Y^2+2(Y-z)^2$，以及张量证明末节的条件熵式
$$
 E_x(Y-z)^2|F|^2\le Ch E_x|F|^2+Ch^2D E_x|\partial F|^2
$$
取 $F=\partial^n U$，初态平均后用张量界的 n、$n+1$ 阶，得到 (1) 中 $1+z^2$ 部分。额外的 $(n+1)^{3/2}$ 因子可吸收入 $C^n$。再用熵式取 $F=R_n$ 及 $i=0,1$ 两个 Poincaré 界，得 Y 部分。空间梯度各分量的条件中心次高斯参数仍为 $Ch$，完全相同得到其余两项。最后用 $n!\le n^n$ 和 $Ch n^{3/2}\le1/2$ 的选择得到指数误差。所有式子先在几乎处处的条件初态上推导，所需导数二矩由稳态与张量界保证。

## 2. 识别真实漂移协方差中的线性首项

令 $H=H(x,y,\text{路径})$ 是任意实探针，位置 y 固定后有 $E_x H=0$、$E_x|H|^4\le1$。允许与终态 Y、响应 U 相关。定义实际条件向量
$$
 C_{x,y}=E_x[H(x,y,\cdot)(Y-z)] .
$$
其空间二范数至多 $C\sqrt{hD}$，因为对任意单位保留方向，条件 Poincaré 给该方向的方差至多 $ChD$。而点值 $C_{x,y}(y)$ 至多 $C\sqrt h$。由 $n=2$ 的 (1)，有
$$
 E\int (1+z^2)\left|
 E_x[H U(Y,y)]-(W C_{x,y})(y)
 \right|^2dy\le C h^2.                                        \tag{2}
$$
右边的 W 是真实响应的条件平均场导数，即静态或时间积分框架中的 Hessian。W 与条件噪声协方差都在**同一个初态 x** 下取值。

记 $B=Y-z$，空间积分内 $m,z,Y$ 取 y 处值。展开三次势给
$$
\begin{aligned}
 E\int H Y^2\langle m,U(Y)\rangle
  ={}&2 E\int z |m|^2 C_{x,y}(y)\,dy\\
    &+E\int z^2\langle m,(W C_{x,y})(y)\rangle dy+O(h).
\end{aligned}                                                   \tag{3}
$$
确实 $E\int z^2|m|^2\le C$，因此对 $z^2$ 项用 (2) 只付 $Ch$。含 $2z B$ 的 $U-m$ 误差由 $E_x H^2 B^2\le Ch$ 与 $E\int |U-m|^2\le Ch$ 控制。$B^2$ 项用 $E_x H^2 B^4\le C h^2$。第二个首项初步上界是 $C\sqrt h$，因为 $D E\int z^2|W|_{\rm HS}^2\le C$，与第一项同阶。不能把它删掉。

## 3. 低频极限下，这条 Hessian 反馈若不消失必须同时占据两种高场尾部

使用 [双频带证明](TWO_BAND_WARD_ZH.md) 中的高带 Brownian 探针，可乘固定常数保证上述条件四矩。这里从 0 到 h 取或在 h 前的一个子区间取，除以 $\sqrt{hV}$。其 Bessel 估计仍给
$$
 \left(E\int |E_x H U(Y)|^2\right)^{1/2}\le C(d+V^{-1/2}),\qquad
 d^2=E_\mu\|\nabla U\|^2 .
$$
这里只用条件概率空间中各个正交噪声方向及 U 的真实带宽。对 $L\ge1$，设
$$
 A_0(L)=E_\mu\int X^2 |U|^2\mathbf1_{|X|>L},\qquad
 A_1(L)=D E_\mu\int X^2 |\partial U|_{\rm HS}^2\mathbf1_{|X|>L}.
$$
二者均有统一上界，未预设一致可积性。令
$I_h=E\int z^2\langle m,E_x H U(Y)\rangle$。则
$$
 \boxed{\quad
 |I_h|\le C L(d+V^{-1/2})+Ch+
 C\sqrt h\prod_{j=0,1}\left[A_j(L/2)+C e^{-c L^2/h}\right]^{1/2} .\quad} \tag{4}
$$

在 $|z|\le L$ 上用 Bessel 和 $E\int z^2|m|^2\le C$。在补集用 (2) 后，以 $\|C_{x,y}\|\le C\sqrt{hD}$ 和 Cauchy 得到 $C\sqrt h$ 乘
$$
 \left(E\int z^2 |m|^2\mathbf1_{|z|>L}\right)^{1/2}
 \left(D E\int z^2 |W|_{\rm HS}^2\mathbf1_{|z|>L}\right)^{1/2}.
$$
对 $F=U$ 或 $\sqrt D\partial U$，在 $|z|>L$，将 $E_x F$ 按 $|Y|\ge |z|/2$ 和补集分开，得到
$$
 z^2|E_x F|^2\le8 E_x[Y^2 |F|^2\mathbf1_{|Y|>L/2}]
 +2 z^2 \Pr_x(|Y-z|>|z|/2) E_x|F|^2 .
$$
第二项前系数由点值条件次高斯界至多 $Ce^{-c L^2/h}$。真实边缘为稳态，代回即得 (4)。

因而沿任意 $d\to0$ 的大盒序列，若 $A_0$ 或 $A_1$ 中有一个满足 $\lim_{L\to\infty}\limsup_R A_j(L)=0$，就有
$$
 \limsup_{h\downarrow0}\limsup_R |I_h|/\sqrt h=0 .
$$
先取大盒，再取 h 下降，最后令 L 增大即可。由 (2)，同样结论适用于 (3) 的第二个首项。若这条反馈保留热噪声首阶，就必须在**场值任意大的位置**同时保持 $X^2|U|^2$ 和 $D X^2|\partial U|^2$ 两种能量的非消失上尾。此处只约束该特定反馈，不据此宣称所有时滞项消失或原质量窗已裁决。同目录 `check_conditional_taylor.py` 核对有限阶恒等式和次数。没有新增任何物理积分或确认集访问。
