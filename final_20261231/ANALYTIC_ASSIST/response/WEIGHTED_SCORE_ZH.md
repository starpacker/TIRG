# 真实条件投影的反集中、向量弱强制性与稀有峰的代价

**适用范围。** 原 M1，物理单位，R≥60，固定驱动 a=.18√3，−.234≤τ≤0。保留原球形投影 P，不引入共轭场调参或替代稳态。承接九小时计划、ROUND_63、ROUND_64、R104–106。零新物理积分、零确认集访问。以下空间和概率积分各自归一。

**结论。** 即使允许切向轮廓依赖当前全场，仍有体积一致的弱强制性。令 g₀=.9352，γ=(1−4×.0648)/6，D=1/V。对任意实或复 f(X,x)，μ 为完整真实稳态，x 为位置，

$$
\mathcal E(f)=g_0D E_\mu\int |\nabla_X f|^2 dx+\gamma E_\mu\int |X(x) f|^2 dx
\ \ge\ .0025\,J(f),\qquad
J(f)=\int_0^\infty 2t\,\Pr_{\mu\times dx}(|f|>t)^{3/2}dt.
$$

J 是一种归一化的 $L^{4/3,2}$ Lorentz 拟范数平方。它控制向量方程在空间和场的乘积测度下的幅值分布。其对偶允许源随体积局域化，且可依赖当前全场。结论弱于 L² 强制性，尚不能排除固定负质量下的真正临界性。另给出 R64 条件杀灭形式在限制倾斜熵时的低谱尾界。

## 1　终端平移中主 Gaussian 项的带权恒等式

原有限维扩散为 $dX=b(X)dt+\sqrt{2/V}\,dW$。对任意确定的保留空间实单位方向 e，设 $Y=\sqrt V\langle e,X\rangle$，Z 为全部正交余坐标。以下所有导数 $\partial_Y$ 均保持 Z 不动。

先核对真实稳态的一个常数。R104 的径向不等式给

$$
9 E\|\nabla X\|^2+.108 E\!\int X^4\le .468\sqrt{E\!\int X^4}+8.8 .
$$

故 $\sqrt{E\int X^4}<12$，$E\|\nabla X\|^2<1.1$。实际平移不变性把空间平均变成每点的期望。用 $K=-\Delta_x\le I$、P 的 L² 收缩和 Minkowski，

$$
(E\|Db(X)e\|^2)^{1/2}
\le 9.234+12/6+2a\sqrt{1.1}<12 .
$$

例如主动项只需 $E\int |\nabla X|^2|\nabla e|^2\le1.1$。不涉及对尖截断的 Lᵖ 乘子假设。

从真实稳态出发，T>0，取适应方向及两个 Itô 积分

$$
U_t=\frac{e-tDb(X_t)e}{\sqrt T},\quad
H=\frac1{\sqrt T}\int_0^T e\cdot dW_t,\quad
M=\frac1{\sqrt T}\int_0^T tDb(X_t)e\cdot dW_t .
$$

记 $D_U$ 为 Malliavin 导数与 U 的内积，计算时不微分 U。线性化方程的精确解给 $D_U X_t=\sqrt{2/(VT)}\,t e$，故 $D_U Y_T=\sqrt{2T}$ 且 $D_U Z_T=0$。又有

$$
\delta U=H-M,\qquad \|M\|_2\le 12T/\sqrt3<7T,
\qquad D_U H=1-\frac1T\int_0^T t\langle e,Db(X_t)e\rangle dt,
\qquad \|D_U H-1\|_2\le6T .
$$

有限维原扩散的多项式矩以及 R104 在有限时间的共同度量切向流上界保证上述各量可积。可先对紧支撑光滑终值用适应积分对偶，再以截断和 L² 极限延伸。空间坐标 x 作为辅助参数时逐点应用，最后对 x 积分，允许 e=e(x) 随位置确定地变化。

令 $S=\partial_Y\log p(Y\mid Z)$ 为真实条件 score，符号由 $E\partial_Y h=-E h S$ 固定。取测试 h 和 $H f^2$ 分别分部，得

$$
-S(X_T)= E[(H-M)/\sqrt{2T}\mid X_T],
$$

$$
E H^2 f^2=E[(D_U H)f^2]+2\sqrt{2T}\,E[H f\partial_Y f]+E[HM f^2].
$$

第二式先对实 f 使用。它保留 H 与终端场的相关性，直接用 Gaussian 尾部去控制条件事件一般会引入额外对数。这里没有假设 H 与正交终态独立。

令 $|f|\le L$，$p=E f^2>0$，$d=\|\partial_Y f\|_2$，$b_*=\|H f\|_2$。期望可含独立的均匀位置 x。由上式，

$$
b_*^2\le p+6TL\sqrt p+2\sqrt{2T}\,b_*d+7TL b_* .
$$

取确定的 $T=\sqrt p/(7L)$，仅为证明选择时间，终端边缘仍为 μ。解该二次不等式可取 $b_*\le2\sqrt p+2\sqrt{2T}d$。代回条件期望得

$$
\boxed{\quad \|S f\|_2\le 3\sqrt{7/2}\,L^{1/2}p^{1/4}+2d .\quad} \tag{1}
$$

由于公式只用 Y 导数，允许 f 仅沿 Y 方向有弱导数。对不连续的 Z 事件可先在 Z 中逼近指示函数，不产生额外 Y 导数。对固定有限 R 的正光滑密度，截断、局部光滑逼近再用 Fatou 即可。复函数或有限分量函数取模，模的导数由原导数范数上包。

## 2　完整正交余场条件下的一维反集中

令 $F(Z)=E[S^2\mid Z]$。在 (1) 取 $f=\mathbf1_A(Z)$ 得

$$
E[F\mathbf1_A]\le(63/2)\sqrt{\Pr(A)},\qquad
\Pr(F>u)\le\min\{1,(31.5/u)^2\}.
$$

因此对任意单位 e，真实 $Y\mid Z$ 的条件密度以高概率不能任意集中。具体地，条件 Cauchy 和分部给 $\operatorname{Var}(Y\mid Z)\ge1/F$，且 $\sup_y p(y\mid Z)\le\sqrt F/2$，后式来自密度的总变差至少为其最大值的两倍。对任何依赖 Z 的中心 m(Z) 和 r,w>0，

$$
\Pr[\Pr(|Y-m(Z)|\le r\mid Z)>w]
\le \min\{1,(31.5)^2(r/w)^4\}.
$$

故 $\Pr[\operatorname{Var}(Y\mid Z)<\epsilon]\le(31.5\epsilon)^2$。这些概率针对真实正交余场分布。在点值方向 $e=e(x)/\sqrt N$，$e(x)$ 是实际正交基的点值向量，$X(x)=\sqrt{N/V}\,Y$。这给出 R64 需要的一维物理坐标的明确转换。

单靠条件 Fisher 小，不能推断 R64 无限制的变分底有同等尾界。很小的概率质量仍可能落在很窄的孤立峰中，变分函数可在该峰具有极大振幅。下一步保留这一代价。

## 3　允许真实场自适应的弱强制性

取上述点值方向，写 $n=N/V\ge4$。定义方向形式

$$
E_*(f)=g_0 d^2+\gamma n\,E[Y^2 f^2]\le \mathcal E(f).
$$

可在固定 x 下使用，也可在乘积空间上使用。对 $Y f^2$ 作真实稳态分部，记 $B=\|Y f\|_2$，由 (1) 得

$$
p\le B\left(4d+3\sqrt{7/2}\,L^{1/2}p^{1/4}\right).
$$

若 $E_*(f)\le\epsilon p^{3/2}/L$，则用 $\sqrt p\le L$ 和二次配方可得

$$
1\le \frac{2\epsilon}{\sqrt{g_0\gamma n}}+\sqrt{\frac{63\epsilon}{2\gamma n}} .
$$

取 $\epsilon=.014$ 右侧严格小于 1，故 $E_*(f)\ge.014p^{3/2}/L$。

现消除振幅上限。对 s>0 取 $f_s=\min\{(|f|-s)_+,s\}$。方向导数仅在 $s<|f|<2s$ 有贡献。逐点对 ds/s 积分，导数项系数最多 log 2，零阶项用 $\int f_s^2 ds/s=(\log 2-1/2)|f|^2$。于是

$$
(\log 2) E_*(f)\ge\int_0^\infty E_*(f_s)\frac{ds}{s}
\ge .014\int_0^\infty s\Pr(|f|>2s)^{3/2}ds=\frac{.014}8 J(f).
$$

这证明开头的常数。若 $f^*$ 为模的递减重排，则 $J(f)=\frac32\int_0^1 u^{1/2}f^*(u)^2du$。全部估计适用于当前场的任意可测轮廓，具有相应方向 Sobolev 正则性即可，无需冻结初值或控制空间 sup。

## 4　条件杀灭底的低谱代价

在固定 x 下，沿用 R64 对完整正交余场 Z 的条件分解，变量改成 Y。对任意可测事件 A 属于 Z、概率 p>0，任取可测条件测试 $g_Z$ 使 $E[g_Z^2\mid Z]=1$。定义

$$
\ell_Z(g)=E[g_0|\partial_Y g_Z|^2+\gamma nY^2g_Z^2\mid Z].
$$

这是 R64 的同一条件费用。对 $f=\mathbf1_A g_Z$ 使用第 3 节，直接有

$$
\Pr(\ell_Z(g)\le\epsilon,\ \|g_Z\|_\infty\le L)\le(\epsilon L/.014)^2.
$$

还有不需要上限的结论。假设 $H=E[ E(g_Z^2\log g_Z^2\mid Z)\mid A]$。在条件概率空间 $\Pr(\cdot\mid A)$ 上取 $|g_Z|$ 的递减重排 h，则 $\int_0^1 h^2=1$、$\int h^2\log h^2=H$，原空间 $J(f)=p^{3/2}(3/2)\int_0^1 u^{1/2}h(u)^2du$。对任意 $0<\alpha<1$，以 $-\alpha\log u$ 在密度 $h^2$ 下用熵变分，再用 Jensen 得

$$
E[\ell_Z(g)\mid A]\ge .00375\sqrt p\,(1-\alpha)^{1/(2\alpha)}e^{-H/(2\alpha)}. \tag{2}
$$

取 α=1/2，若平均条件费用不超过 ε，则 $p\le (\epsilon e^H/.001875)^2$。条件低谱与高权重选择不可免费兼得。以上均对任意可测选取成立。若对截断测试族取下确界，可以用可数紧支撑光滑试探、阈值略放宽再取极限。没有证明无条件的 $\mathrm{ess\ inf}_Z\lambda_R$ 有正下界。

同理对 R64 的实际敏感度倾斜密度 w（相对于 μ×dx，积分为 1），取 $f=\sqrt w$、p=1 得

$$
D_{\rm KL}(w\Vert 1)\ge 2\alpha\log\frac{.00375}{\mathcal E(\sqrt w)}+\log(1-\alpha).
$$

若真实易感 χ 发散且负质量趋零，R63 给 $\mathcal E(\sqrt w)\le |\tau|+1/\chi$。因此真实积分敏感度的倾斜熵至少以 $[2-o(1)]\log(1/(|\tau|+1/\chi))$ 增长。这里的熵针对灵敏度权重，不是电影 KL。

## 5　附加的向量频域结论

仅陈述超出有界 Fourier 源的部分。取 $G=I-.0648K$，$\mathcal A=L+(Db)^T$ 在保留空间值的函数上作用。令

$$
J_*(h)=\tfrac23\int_0^1 u^{-1/2} h^*(u)^2 du.
$$

由重排不等式与 Cauchy，$|E\langle f,h\rangle|\le\sqrt{J(f)J_*(h)}$。τ=0 时对 $\operatorname{Re}z\ge0$、$(z-\mathcal A)u=h$，R63 的实部估计给

$$
.0025 J(u)\le \mathcal E(u)\le \Re E\langle u,Gh\rangle,\qquad
\sqrt{J(u)}\le400\sqrt{J_*(Gh)} .
$$

这允许源项依赖任意全场状态，且只需 $Gh\in L^{4,2}$。空间局域支撑的源可以用实际分布的幅值定价。对固定 R，若需在虚轴取逆，可先注意 $\|Xu\|^2\ge c_R\|X\|^2\|u\|^2$ 对两个保留三角多项式成立，因为单位球面紧且非零三角多项式的乘积不能恒零。由此形式有尾部紧性，局部由真实有限维正光滑密度及 Rellich 紧性，故固定 R 的 $\mathcal E$ 在保留向量上有严格正的 L² 底。相应演化的能量估计和 Laplace 表示给固定 R 的逆。未使用 $c_R$ 的体积一致下界；有体积一致常数的是上面的 Lorentz 映射。

**限制和复核。** 这一算子界不提供体积一致的 L² 到 L² 逆，不把静态响应等同于稳态协方差。仍未覆盖 −.234、−.15625 等实际深负质量的完整杀灭判定。运行同目录 `python3 -B check_weighted_score.py` 仅复核确定性常数，不运行模型。
