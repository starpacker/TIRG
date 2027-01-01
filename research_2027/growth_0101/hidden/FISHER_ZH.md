# 全剩余场的条件 Fisher 余项与局部平移

这里处理固定驱动原 M1 的真实平滑稳态。沿用同一协作分支
中的 [RAW_ZH.md](../../collective_0101/analysis/RAW_ZH.md)、[CURRENT_ZH.md](../../collective_0101/analysis/CURRENT_ZH.md) 的记号与原球投影。
取 $V=R^3,D=V^{-1}$，归一化 Haar 空间平均，$P$ 为单位球投影，
$L$ 为固定维数零模或长波块投影，$H=P-L$，$x=LX,Y=HX$。
对 $0\le\beta\le .234$，包括 $.15625,.234$，所有常数一致。
记 $s=\partial\log\rho$，$u^\circ=u-E[u\mid Y]$，
$F_c=E\|(Hs)^\circ\|^2$，$H_B=V E\|x^\circ\|^2$。

**结论。** 对所有充分大盒，
$$
 \begin{split}
 D F_c&\le C\big(1+V^{1/4}\sqrt{H_B}\big),\\
 \left|\Delta_B-V E\|(Hb)^\circ\|^2\right|
       &\le C\big(1+V^{1/4}\sqrt{H_B}\big).                         \tag{1}
 \end{split}
$$
特别地 $H_B\le CV$ 给出 $D^2F_c=O(V^{-1/4})$，完整条件得分对
$\Delta_B/V$ 的修正至多为 $O(V^{-1/4})$。若 $H_B/\sqrt V\to\infty$，
该修正相对 $H_B/V$ 也趋零。式 (1) 本身不把条件漂移方差压到次线性。

另外，任意固定幅度、带限、局域的平移 $w_z$ 都渐近保持给定 $Y$ 的
整个 $x$ 后验，精确陈述见第 3 节。这对只保留零模作隐变量也成立。

## 1. 不截断二次方向的散度估计

原漂移为
$$
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\quad a=.18\sqrt 3,
 \qquad K=-\Delta.
$$
对 $E_B$ 的规范实 Fourier 基 $e_i$，$x=\sum_i x_i e_i$。
直接展开
$$
 H b(X)=H b(Y)+\sum_j u_j(x)\eta_j(Y)
$$
其中 $u_j$ 为一至三次单项式。对应的方向可取
$$
 H[-Y^2e_i/6+2a\nabla Y\cdot\nabla e_i],\qquad
 H[-Ye_i e_l/6+a\nabla e_i\cdot\nabla e_l],\qquad
 -H(e_i e_l e_m)/18.
$$
各和按有序下标求和。令 $Q(X)=\int X^4$。统一对每个方向
$\eta=\eta_j$，有
$$
 \|\eta(Y)\|^2\le C(1+Q(X)),\qquad
 \|\partial_X\eta(Y)\|_{\rm HS}^2\le CV(1+\|X\|^2).
$$
这里 $\int Y^4\le C Q(X)$，实带内正交基的逐点平方和与梯度平方和
都是 $O(V)$。仅用正交投影的二范数收缩性，无需尖球的一致无穷范数界。

所需的散度估计是
$$
 E|\operatorname{div}_Y\eta+\eta\cdot Hs|^2\le C V^{3/2}.          \tag{2}
$$
证明采用 `CURRENT_ZH.md` 第 2 节的终点变分，在最后
$\tau=V^{-1/2}$ 个时间单位实施。令真稳态路径从 $0$ 运行到 $1$，
$J_t=Db(X_t)$，$e=\eta(Y_1)$，$r_t=(t-1+\tau)/\tau$。
在 $1-\tau\le t\le1$ 取
$$
 p_t=(e/\tau-r_t J_t e)/\sqrt{2D},
$$
区间外取零。逐路径线性受控变分在此区间恰为 $r_t e$，
所以 $\int\mathfrak D_t X_1 p_t\,dt=e$，其中 $\mathfrak D$ 为对原 Brownian
噪声的 Malliavin 导数。$e$ 预见终点，必须使用散度等距式。

带限场的 $\|X\|_\infty\le C V^{1/4}Q(X)^{1/4}$ 来自球外光滑扩展核
及 Hölder，不把尖球本身当成光滑核。又 $\|\nabla X\|_\infty\le C\|X\|_\infty$。
因此
$$
 \|J_t\|_{\rm op}^2\le CV(1+Q(X_t)),\qquad
 \|D^2b(X_t)[\cdot,e]\|_{\rm HS}^2
 \le CV(\|X_t e\|^2+\|\nabla e\|^2)
 \le C V^{3/2}(1+Q(X_t))(1+Q(X_1)).
$$
最后一式直接用 $D^2b(X_t)[z,e]=P[-X_t ze/3+2a\nabla z\cdot\nabla e]$。
由 [RARE_ZH.md](../../collective_0101/analysis/RARE_ZH.md) 第 2 节的势能尾界，任一固定阶 $Q$ 的矩一致有界。
故
$$
 E\int\|p_t\|^2dt\le CV(\tau^{-1}+\tau V).
$$
原流一阶导数估计在一单位时间上给出
$\|\mathfrak D_s X_t\|_{\rm op}\le C\sqrt D$。在上述终点区间内
$$
 \sqrt{2D}\mathfrak D_s p_t=
 (I/\tau-r_t J_t)\partial_X\eta(Y_1)\mathfrak D_s X_1
  -r_t D^2b(X_t)[\mathfrak D_s X_t,e].
$$
先取 Hilbert–Schmidt 范数平方，用前面各估计及 Cauchy，再对
$s\in[0,1]$ 和长度为 $\tau$ 的 $t$ 区间积分，得
$$
 E\iint\|\mathfrak D_s p_t\|_{\rm HS}^2dsdt
 \le C V(\tau^{-1}+\tau V)+C\tau V^{3/2}.
$$
散度二矩由最后两个估计之和控制，代 $\tau=V^{-1/2}$ 即为 $O(V^{3/2})$。
对光滑紧支测试做 Brownian 散度对偶和终点密度分部，
$E[\delta_W p\mid X_1]=-(\operatorname{div}_Y\eta+\eta\cdot Hs)(X_1)$，
条件 Jensen 证 (2)。固定盒的多项式可先截断，以上矩界保证一阶 Gaussian
Sobolev 范数收敛。此处不对预见过程使用 Itô 等距式。

## 2. 条件 Fisher 与方向信息增量

按 `RAW_ZH.md` 式 (4)、(5)，记
$F_x=E\|Ls\|^2,R_x=-E\operatorname{div}_x Lb$，有
$$
 D(F_c+F_x)-R_x=E\langle (Hb)^\circ,(Hs)^\circ\rangle,
 \quad
 \Delta_B=V E\|(Hb)^\circ\|^2+2R_x-2DF_x-DF_c.
$$
已知 $|R_x|+DF_x\le C$。每个 $\eta_j$ 及其散度均由 $Y$ 确定，
故右侧配对之和逐项等于
$$
 E\left[u_j^\circ(\operatorname{div}_Y\eta_j+\eta_j\cdot Hs)\right].
$$
给定 $Y$ 取两份条件独立的 $x,x'$，二者全场边缘均为真实稳态。
在两份 $Q\le M$ 上各个单项式一致 Lipschitz，固定充分大 $M$ 的补集
用指数尾和 Cauchy，得到 $E|u_j^\circ|^2\le C H_B/V+Ce^{-cV}$。
与 (2) 作 Cauchy，方向数固定，即得 (1)。

## 3. 任意固定局部平移保持低块后验

令 $\pi_Y(dx)$ 为 $x\mid Y$ 的平滑密度，取实场
$$
 w_z(y)=D\sum_{k\in\mathrm{ran}(H)}\xi_k e^{ik\cdot(y-z)},\qquad
 \xi_{-k}=\overline{\xi_k},\quad |\xi_k|\le C_0.
$$
这里求和取 $H$ 保留的频点。无需 $\xi$ 光滑。则对任意固定 $A<\infty$
$$
 \sup_z E\sup_{|r|\le A}\|\pi_{Y+rw_z}-\pi_Y\|_{\rm TV}
       \le C_{A,C_0}/\log V .                                      \tag{3}
$$
TV 取概率差上确界。先记
$G_z(Y)^2=\int|\partial_{w_z}\log\pi_Y(x)|^2\pi_Y(dx)$。
条件得分等于 $(Hs)^\circ$，以 $z$ 的归一化 Haar 测度积分，并用平移不变性
使每个 $z$ 的期望相同，有
$$
 E G_z(Y)^2
 =D^2\sum_{k\in\mathrm{ran}(H)} |\xi_k|^2 E|((Hs)^\circ)_k|^2
 \le C D^2 F_c\le C V^{-1/4}.
$$
若 $B$ 成共轭闭合 Fourier 块，空间平移作用于 $x$ 是正交变换，
故上述期望相同。局部平移不作用于 $x$。沿线段积分密度导数并用 Cauchy，
左侧内层上确界至多
$\min(1,\frac12\int_{-A}^A G_z(Y+tw_z)dt)$。
以下用停时处理沿线段改变的采样律，单纯端点 Fisher 界不够。

在真实稳态区间 $0\le s\le1$，考察路径 $X_s+s t w_z$。
对应无量纲 Brownian 控制为
$$
 u_s(t)=\frac{tw_z+b(X_s)-b(X_s+s t w_z)}{\sqrt{2D}} .
$$
由 $\|w_z\|_\infty+\|\nabla w_z\|_\infty\le C$，
$\|w_z\|^2+\|\nabla w_z\|^2\le CD$，平移不变的点态四矩界，
展开三次差和梯度平方差给
$E\int_0^1\sup_{|t|\le A}\|u_s(t)\|^2ds\le C_A$。
令好事件为这个积分不超过 $M$，坏概率至多 $C_A/M$。
对每一 $t$，在累计上确界能量达到 $2M$ 时停控，随后按真方程演化。
好事件上受控终点仍为 $X_1+t w_z$。
停控的随机指数满足 Novikov，Girsanov 换测度后受控过程服从真方程，
初始律保持不变。逆似然比在新测度下二阶矩至多 $e^{2M}$，
由随机指数平方配方及能量上限立即得到。故
$$
 E[\mathbf1_{\rm good}G_z(Y_1+tw_z)]\le e^M (E G_z(Y_1)^2)^{1/2}.
$$
固定 $z$ 的好事件同时覆盖所有 $t$。取 $M=(\log V)/16$，
再加坏事件的 TV 上界即证 (3)。

式 (3) 只允许有限幅度的局域改动。对整个空间同时施加宏观位移，
控制能量一般随体积增长，不能由 (3) 推出同样结论。
