# 零模和软频共振组三元的真实电流积分不能任意小

沿用 [真实电流时钟](DYNAMIC_CURRENT_ZH.md) 的原 M1 和记号。$D=V^{-1}=R^{-3}$，$K=-\Delta$，场坐标梯度记 $\partial$，$S=\partial\log\rho,\ j=b-D S$。实对称矩阵 $\mathsf J$ 是电流的 V 倍有号 Green–Kubo 积分。它在共轭 Fourier 平面上为标量，记为 $J_\xi=J_{-\xi}$。以下对全部充分大盒、$0\le\beta=-\tau\le.234$、原 $a=.18\sqrt3$ 一致。

**定理。** 存在常数 $\kappa>0$，使每个 $\epsilon>0$ 都有 $c_\epsilon>0$ 满足
$$
 \boxed{\quad J_0\ge c_\epsilon V^{-85/36-\epsilon},\qquad
 J_\xi+J_\eta+J_\zeta\ge c_\epsilon V^{-85/36-\epsilon}\quad}       \tag{1}
$$
对所有 $\xi+\eta+\zeta=0,\ \max(|\xi|,|\eta|,|\zeta|)\le\kappa$ 的保留频率成立，允许重复。例如 $2J_\xi+J_{2\xi}$ 有此下界。若 $\xi=(l,l,0)/R$ 及其立方对称像，$|\xi|\le\kappa$，则 $J_\xi$ 单独有同阶下界，因为可与 $(-l,0,l)/R,(0,-l,-l)/R$ 共振且三者对称等价。零模若另满足 $|E\langle KX,\partial b_0\rangle|\ge c_*>0$，其指数可改成 $85/54+\epsilon$。

这里单个下界趋零，补足 [小值计数定理](DYNAMIC_CURRENT_ZH.md) 对零模和极少数软频率没有约束的缺口。$\mathsf J+\mathsf S=I$ 同时使这些下界变成真实得分时钟距 1 的缺口。不需要臆测全场时钟，也不把电流的平方时钟当作它与磁性 Poisson 解的配对符号。

## 1. 定向漂移导数与三波证据

令 $h$ 为实单位向量，由至多三个余弦或常数组成，允许频率随 R 变化。以下导数均沿固定方向，在该盒中 h 不依赖 X。写
$$
 B=\langle h,b\rangle,\quad j_h=\langle h,j\rangle,\quad
 H=\partial B,\quad H_*=\partial_h b,\quad
 v=K P(Xh)-P(XKh),\quad w=\partial_h v .
$$
由原漂移导数的反对称部分，$H=H_*+2av$。另有
$$
 \partial_h H=-P(Xh^2)/3+2aP|\nabla h|^2+2aw,\qquad
 w=K P(h^2)-P(hKh).
$$
设 $Y=\langle v,H\rangle$。与 [零模有号式](ZERO_CURRENT_ZH.md) 式 (3) 同样地，用零模换成 h 得
$$
 E[j_h L F(B)]=-2aD E[F'(B)Y] .
$$
取 $F=t^2/2$，再用 $E[j_h Y]=E[B Y]+D E\partial_h Y$，即
$$
 E[j_h(B LB+D\|H\|^2+2aD Y)]=2aD^2 E\partial_h Y .              \tag{2}
$$
与零模情形的差异全在右侧的导数。

给定三波组，取 $h$ 为 $\cos(\xi\cdot x)+\cos(\eta\cdot x)+\cos(\zeta\cdot x)$ 除以其空间二范数，后者在 1 与 3 之间。为验证下界，至少一项是常数时显然，均非零时用余弦正交及所有系数非负。此时 $\|h\|_\infty\le3$，$\|\nabla h\|_\infty\le3\kappa$，$\|w\|\le C\kappa^2$。由原有场矩，
$$
 E\partial_hY=-\tfrac13 E\langle v,P(Xh^2)\rangle+O(\kappa^2).
$$
空间平移对称使
$$
 E\langle v,P(Xh^2)\rangle
 =\sum_\lambda \widehat h_\lambda\,\widehat {h^2}_\lambda
 \sum_{|p|,|p+\lambda|\le1}
 (|p+\lambda|^2-|\lambda|^2)\, E|\widehat X_p|^2 .             \tag{3}
$$
这里使用原球截断，未把频率溢出项假作零能量。对外和中有贡献的 $|\lambda|\le\kappa$，取 $\kappa\le1/12$。内和中 $1/3\le |p|\le1/2$ 的部分有统一严格正下界，由于权至少 $1/18$，格点数至少 $cV$，而 [终端平移](DYNAMIC_CURRENT_ZH.md) 给每个频率 $E|\widehat X_p|^2\ge c/V$。其它可能的负贡献大小至多 $\kappa^2 E\|X\|^2\le C\kappa^2$。外和的系数非负且和为 $\int h^3\ge1/216$，只需取一组和为零的三个频率。选充分小固定 $\kappa$ 后，
$$
 E\partial_hY\le-c<0 .                                           \tag{4}
$$
包含零模时同样成立。特别取三波均为零即得 $h=1$ 和 $\partial_hY=-\int|\nabla X|^2/3$。

## 2. 定向静态下界

记 $x=\|j_h\|_{L^2(\mu)}$，$\alpha=13/36$，$r=1+\alpha/2=85/72$。有
$$
 x\ge c D^r,\qquad \|LB\|_2^2\le C D^{-\alpha}(x+D).           \tag{5}
$$
给出从 [定向对易估计](CURRENT_POWER_ZH.md) 转用所需的细节。该文式 (3) 只用固定方向平移和 $L$ 的乘积法则，故仍有
$$
 E[F LB]=-E[j_h LF]+D E\langle H_*-2H,\partial F\rangle.
$$
$H_*,H,Y,LB$ 各固定阶矩一致有界，$\|\partial LB\|_p+\|L^2B\|_p\le C_p D^{-\alpha}$。事实上 $\|h\|_\infty,\|\nabla h\|_\infty,\|Kh\|_\infty$ 一致有界，$DH$ 的算子范数至多 $C(1+\|X\|_\infty)$，Hilbert–Schmidt 范数平方至多 $CN(1+\|X\|^2)$，由对上面 H 公式逐坐标求和可见。$D\Delta_X B$ 仍为系数有界的仿射函数。其余乘积估计与该文第 2 节相同。取 $F=LB$ 即证 (5) 第二项。

再用终端平移 $\|D S_h\|_p\le C_p\sqrt D$，$S_h=\langle h,S\rangle$，因为 h 的个数有界且各基方向都有此界。若 $x\le D^r$，在对易式取 $F=B^2 LB$，与该文式 (6) 逐项完全相同，得到 $\|B LB\|_2\le C D^{1-\alpha/2}$。式 (2)、(4) 给 $cD^2\le Cx D^{1-\alpha/2}$，即得 (5) 第一项。若 $|EY|\ge c_*$，用 $F(t)=t$ 的有号式与 (5) 第二项，更有 $x\ge c D^{85/108}$。

## 3. 得分的反向生成元与一阶导数

关键在于将静态下界转换成**有号积分**时避免未知的盒谱隙。写
$$
 \operatorname{div}_\rho W=\operatorname{div} W+\langle S,W\rangle,\qquad
 L^\dagger=D\Delta_X+(2D S-b)\cdot\partial .
$$
对真实稳态方程 $L^*\rho=0$ 沿任意确定方向 h 求导，得
$$
 L^\dagger S_h=\operatorname{div}_\rho H_* .
$$
因此有精确等距的交叉项
$$
 D E\|\partial S_h\|^2 = E\langle\partial S_h,H_*\rangle,\qquad
 E\|\partial S\|_{\rm HS}^2 \le D^{-2} E\|Db\|_{\rm HS}^2\le C D^{-3}. \tag{6}
$$
第二式对全部实正交 Fourier 基求和。固定盒中这些分部可先用光滑径向截断 $\theta_M^2 S_h$ 测试，$\theta_M=1$ 于半径 M 球内，半径 $2M$ 外为零，前两阶导数分别 $O(M^{-1})$、$O(M^{-2})$。由 $L^\dagger(S_h^2)=2S_h L^\dagger S_h+2D\|\partial S_h\|^2$，稳态下左端加权积分为 $E[S_h^2 L(\theta_M^2)]\to0$。$S_h$ 与 $L^\dagger S_h$ 有固定盒多项式增长，由 [真实密度尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 即得。先由 Fatou 得 $\partial S_h\in L^2$，再去截断对散度作分部，得到 (6)。未使用体积一致的点态对数密度曲率。

对光滑多项式向量 W，两次分部给
$$
 E(\operatorname{div}_\rho W)^2
 = E\operatorname{tr}((DW)^2)-E\langle W,(\partial S)W\rangle .   \tag{7}
$$
例如先把外层散度移为 $-W\cdot\partial$，再用
$\partial_i\operatorname{div}_\rho W=\operatorname{div}_\rho(\partial_i W)+\langle\partial_i S,W\rangle$ 即得。此处第一项不必非负。取 $W=2H-H_*=H+2av$，由 (6)、$E\|W\|^4\le C$ 和 $E\|DW\|_{\rm HS}^2\le C/D$，
$$
 \|D\operatorname{div}_\rho W\|_2\le C D^{1/4}.
$$
而
$$
 L^\dagger j_h=-LB+D\operatorname{div}_\rho W .
$$
若 $x\le D$，用 (5) 和 $(1-\alpha)/2>1/4$ 得 $\|L^\dagger j_h\|_2\le C D^{1/4}$。若 $x>D$，用 $\|LB\|_2\le C$ 即可。两种情形分别有
$$
 D^2 E\|\partial j_h\|^2=-D E[j_h L^\dagger j_h]\le
 \begin{cases}
 C D^{5/4}x,& x\le D,\\
 CD x,&x>D .
 \end{cases}
$$
由 $r=85/72<5/4$ 和 (5)，统一得到
$$
 D\|\partial j_h\|_2\le C x.                                   \tag{8}
$$

## 4. 从静态下界到真实有号积分

令 $U=\partial(-L)^{-1}j_h$。稳态能量恒等给 $\|U\|_2^2=h^T\mathsf J h$。用 $j_h$ 自身测试 Poisson 方程，
$$
 x^2=E\langle U,D\partial j_h-j_h j\rangle .                   \tag{9}
$$
先截断 $j_h$ 再去截断，由 (6) 和实际矩可行。对任意 $0<\delta<1$，Hölder 给
$$
 \|j_h j\|_2\le x^{1-\delta}
        \big\||j_h|^\delta\,\|j\|\big\|_{2/\delta}
 \le C_\delta x^{1-\delta}.
$$
这里 $\|\|j\|\|_p$ 对任意固定 p 一致有界。确实原漂移有该界；$D S$ 部分由每个基方向的末窗得分界用 Minkowski 对平方和求和即得。具体地，真实稳态路径上
$$
 S_i(X_1)=E\!\left[-\int_0^1(e_i-t Db(X_t)e_i)\cdot dW_t/\sqrt{2D}
                     \,\middle|\,X_1\right] ,
$$
有界光滑测试下由确定终点平移求一阶导数。对每个实 Fourier 基，$\|Db\,e_i\|\le C(1+\|X\|_4^2)$ 一致，故随机积分矩不等式给 $\|D S_i\|_p\le C_p\sqrt D$。固定盒下位移趋零的求导可直接用 [末窗平移](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 的指数表示，控制的平方积分至多 $C_R |t_0|^2\int_0^1(1+\|X_s\|_4^4)ds$，$t_0$ 为小位移。指数 Lyapunov 界与 Jensen 保证所需的局部一致可积。

由 (8)、(9) 得
$$
 h^T\mathsf J h\ge c_\delta x^{2+2\delta}\ge c_\delta D^{2r(1+\delta)} .
$$
任取足够小的 $\delta$，再用 h 的频率支撑和 $\mathsf J$ 的平移对称性，即得 (1) 和有条件的改进。只使用实际完整漂移、稳态方程和原保留球，没有新增物理积分或访问确认集。

同目录 [check_soft_current.py](check_soft_current.py) 核对定向反对称项、三波系数、权的下界及幂次转换。
