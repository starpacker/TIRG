# 一帧与真实概率流的正交分解

保留[整块删除](OBSERVER_ZH.md)的原方程、$x=LX$、$Y=HX$、热环 $S$、光滑乘子 $T$ 和 $N=\max(|B|,|B+B|)$。本篇的记录只有**一份**剩余场快照 $Y$。令 $\rho$ 是真实有限盒稳态密度，定义概率流速度
$$
                    v(X)=b(X)-D\partial\log\rho(X).
$$
全熵产生率按 $V E\|v\|^2$ 计。$v$ 定义在完整场上，无须假定从剩余场一帧看得到它。下文的投影方向和增益只用剩余场；被投影的实际流仍来自原稳态。记 $z^\circ=z-E[z\mid Y]$，上标只指给定同一时刻的 $Y$。

## 1. 主等式

存在仅由 $Y$ 和模型参数决定的实线性读出 $J_Y$，只作用于 $S$，输出 $E_B$，$\|J_Y\|_{\rm op}\le e^{CN}$。对充分大盒和 $N\le c_*\log V$ 有
$$
 \boxed{\quad V E\|x^\circ-J_Y v^\circ\|^2\le e^{CN} .\quad}       \tag{1}
$$
更精确地，在 $Y$ 已知时，连漂移变化 $J_Y b^\circ$ 与 $x^\circ$ 的均方差都为指数小量；换成 $v^\circ$ 后损失至多热尺度。还有一个完全显式、无需先作条件平均的快照函数 $F(Y)$，满足
$$
 \boxed{\quad V E\|x-F(Y)-J_Y v\|^2\le e^{CN} .\quad}              \tag{2}
$$
其中 $F$ 与 $J$ 不使用未知稳态得分，具体构造见第 3 节。这里把方向依赖于场的概率流和漂移联系起来，不能根据任意确定 Fourier 坐标的得分方差直接推出 (1) 或 (2)。

对任意单位实向量 $u\in E_B$，置
$$
 \chi_u=V\operatorname{Var}\langle u,x\rangle,\quad
 A_u=V\operatorname{Var}E[\langle u,x\rangle\mid Y],\qquad
 C_u=V E|\langle u,J_Y v^\circ\rangle|^2 .
$$
则
$$
 \boxed{\qquad |\sqrt{\chi_u-A_u}-\sqrt{C_u}|\le e^{CN} .\qquad}   \tag{3}
$$
若 $N$ 固定且 $\chi_u\to\infty$，则 $(A_u+C_u)/\chi_u\to1$，即使全部方差来自稀有事件也成立。两部分正交。第一部分是剩余场**一帧**已能预测的方差。第二部分是热环概率流在同一剩余场下随被删块变化的部分。若第一部分不足以解释全部主阶差异，则实际概率流必须在这些方向上出现超热强度。若该流的条件变化只有热尺度，一帧就足够。式 (3) 不把这个条件当成已经满足的性质。

## 2. 随场选择的方向，得分必须连散度一起计算

取光滑向量场 $\eta(X)$，满足对全部 $X$ 有
$$
 \|\eta(X)\|_\infty+\|\nabla\eta(X)\|_\infty
       +\|\partial_X\eta(X)\|_{\rm op}\le K_0.
$$
前两项是空间上确界，最后是保留场空间二范数诱导的算子范数。写 $\operatorname{div}_X$ 为有限维场坐标散度。那么
$$
 \boxed{\quad E|\operatorname{div}_X\eta+
               \eta\cdot\partial\log\rho|^2\le C V K_0^2.\quad}    \tag{4}
$$
这不要求 $\rho$ 对数凹或已知其 Hessian。散度本身可为广延量，不能抹掉。

**证明。** 从独立稳态初值运行一单位真时间，记 $e=\eta(X_1)$，$J_s=Db(X_s)$。在原 Brownian 空间的导数和散度分别记为 $\mathfrak D,\delta_W$。取允许预见终点的过程
$$
 p_s=(e-sJ_s e)/\sqrt{2D},\quad 0\le s\le1 .
$$
沿给定路径，$\int_0^1\mathfrak D_s X_1\,p_s\,ds=e$，因为受控线性变分的解恰为 $s e$。此处只是变分核与向量收缩，没有对 $e$ 再求导。然而 $p$ 通常**不适应**，不能把其散度当作普通 Itô 积分。

给出所需二矩界。由 $J_s z=(-9K+\beta)z-P(X_s^2 z)/6+2aP(\nabla X_s\cdot\nabla z)$ 和稳态四矩，
$$
 E\int\|p_s\|^2ds\le CVK_0^2,\qquad E\|J_s\|_{\rm HS}^2\le CV .
$$
后式用实正交带内基的逐点平方和及梯度平方和皆为 $O(V)$。由原传播子界，$\|\mathfrak D_r X_s\|_{\rm op}\le C\sqrt D$，故 $\|\mathfrak D_r e\|_{\rm op}\le C K_0\sqrt D$。从而
$$
 E\|(I-sJ_s)\mathfrak D_r e\|_{\rm HS}^2\le C K_0^2 .
$$
剩下一项是 $D^2 b(X_s)[\mathfrak D_r X_s,e]$（此处 $D^2 b$ 指二阶微分）。算子 $z\mapsto P[-X_s e z/3+2a\nabla z\cdot\nabla e]$ 的 Hilbert–Schmidt 范数平方期望至多 $CV K_0^2$，再与 $\mathfrak D_r X_s$ 复合即可。于是
$$
 E\int\!\!\int\|\mathfrak D_r p_s\|_{\rm HS}^2\,dr\,ds\le CV K_0^2 .
$$
由 Gaussian 分部两次得到
$E|\delta_W p|^2=E\|p\|^2+E\int\!\!\int\operatorname{tr}[(\mathfrak D_r p_s)(\mathfrak D_s p_r)]drds$，
第二项绝对值由刚才的平方积分控制。可先对有限维光滑柱向量用 $\delta_W p=\sum_i(W_i p_i-\partial_i p_i)$ 验证，再按一阶 Gaussian Sobolev 范数取极限。原有限盒的场变分可由停时截断和全局一阶流界、有限阶矩取极限。

对任意紧支撑光滑测试 $\phi$，由散度对偶性
$$
 E[\phi(X_1)\delta_W p]=E\langle\partial\phi(X_1),e\rangle
   =-E[\phi(X_1)(\operatorname{div}_X\eta+\eta\cdot\partial\log\rho)(X_1)] .
$$
条件 Jensen 即证 (4)。先取各个常基向量即可知每个固定盒的完整得分平方可积，故以下条件投影均有定义。特别地当 $\eta=\eta(Y)$，散度由 $Y$ 确定。在同一剩余场条件下，得分投影的涨落二矩至多为 $CV K_0^2$，无论该投影的条件均值多大。

## 3. 构造可微测试，再做精确的代数反演

[两帧定理](TWO_FRAMES_ZH.md)的对偶测试只要求可测，不能直接用于 (4)。下面构造光滑且导数可控的测试。**最后的矩阵求逆不需要求导**，这是把散度的代价限制在热尺度的关键。

记 $d=n+m$，$e_i$ 为 $E_B\oplus E_2$ 的固定实正交基。将[热环方程 (2)](OBSERVER_ZH.md)的两组列经光滑环乘子作用后写成
$$
 A_i(y)=(T\mathcal A_Y e_i)(y),\qquad A(y)=(A_1(y),\ldots,A_d(y)).
$$
$TS=T$。采用[两帧式 (2)](TWO_FRAMES_ZH.md)由光滑环网论证直接保证的一范数良态事件，对任意实单位向量 $a_0$，
$\int|A\cdot a_0|\ge e^{-C_0 N}$。还限制 $Q(Y)=\int Y^4\le C n$、$\|Y\|\le C$，如[两帧第 3 节](TWO_FRAMES_ZH.md)，例外概率至多 $C e^{-c\sqrt V}$。这些限制全由 $Y$ 可判。

定义 $\widetilde A$ 的方法与 $A$ 相同，只在式中的 $Y^2$ 处换成 $b_M(Y)^2$。取光滑实截断 $b_M$，在 $[-M,M]$ 上为恒等映射，$|b_M|\le2M,\ |b_M'|\le C$，$M=e^{C_3 N}$。具体取 $b_M(y)=M\phi(y/M)$，$\phi$ 光滑紧支撑，在 $[-1,1]$ 等于自变量且 $|\phi|\le2$，从而二阶导数也有界。主动项及一次项不截断。因 $T$ 有一致空间一范数核界，良态上
$$
 \int|A-\widetilde A|\le C\sqrt d\,Q(Y)/M^2,\qquad
             \int|\widetilde A|\le C(1+N)^k .
$$
这里选取各对实基为规范正余弦，空间上确界与物理导数一致有界。第一式用 $Y^2{\bf1}_{|Y|>M}\le Y^4/M^2$ 并增大常数。置
$$
 w_i=\widetilde A_i/\sqrt{1+|\widetilde A|^2},\quad
 \eta_i=T w_i,\quad
 \mathcal E_Y z=(\langle\eta_i,z\rangle)_{1\le i\le d},\quad
 B_Y=\mathcal E_Y\mathcal A_Y .
$$
$\|\eta_i\|_\infty+\|\nabla\eta_i\|_\infty\le C$，因为 $|w_i|\le1$。场导数的算子范数全局至多 $C\sqrt d(1+M)$，逐列使用截断平方的一阶导数界及带内空间梯度收缩，最后用 $w$ 关于 $\widetilde A$ 的逐点 Lipschitz 界 1。故每一列均满足 (4)，$K_0\le e^{CN}$。

由 $T$ 自伴，$B_Y=\int w A^\top$。将 $A$ 换成 $\widetilde A$ 时算子误差至多 $\int |A-\widetilde A|$。换后矩阵的每个单位二次型由 Cauchy 下界为
$$
 \int\frac{(\widetilde A\cdot a_0)^2}{\sqrt{1+|\widetilde A|^2}}
 \ge\frac{(\int|\widetilde A\cdot a_0|)^2}{\int\sqrt{1+|\widetilde A|^2}} .
$$
取 $C_3$ 充分大，使误差小于此统一下界的一半，故良态上 $\sigma_{\min}(B_Y)\ge e^{-CN}$。在良态令 $K_Y$ 为 $B_Y^{-1}$ 的前 $n$ 行，其余时刻设为零。定义
$$
 J_Y=K_Y\mathcal E_Y,\qquad
 F(Y)=-K_Y\big[\mathcal E_Y b(Y)+D(\operatorname{div}_X\eta_i)_{i=1}^d\big].
$$
由原漂移的精确分解，良态上
$$
 J_Y[b(X)-b(Y)]=x,\qquad
 x-F(Y)-J_Y v(X)=D K_Y
       (\operatorname{div}_X\eta_i+\eta_i\cdot\partial\log\rho)_{i=1}^d .
$$
这也给出了散度修正的符号。坏态上 (2) 左侧差为 $x$，由四矩和例外概率控制。用 (4) 即得 (2)，再正交扣除给定 $Y$ 的期望得 (1)。对 $b$ 本身无需散度修正，坏态误差即上述指数小量。(3) 由全方差和二范数三角不等式得到。

## 4. 这对耗散意味着什么

对 $u$ 令 $\Pi_u(Y)$ 是到实际热环方向 $J_Y^\top u$ 的正交投影，方向为零时取零。则
$$
 C_u\le e^{CN}\, V E\|\Pi_u(Y)v^\circ\|^2
       \le e^{CN}\, V E\|\Pi_u(Y)v\|^2 .
$$
因此若整块的某个发散信号在剩余场快照中损失了正比例方差，则**一条仅由剩余场选择的热环方向**必须承担至少同阶的流能量（固定块）。这里是原全场概率流的投影，不能解释为只看该热环就能测得等量路径 KL。正则背景本来也可能广延，不能据此宣称奇异 EPR 的指数已得到。

另一边，若把完整流朝上述方向投影也只有热尺度，则 (2) 的显式单帧统计 $F(Y)$ 已重建到热尺度。严格平衡时 $v=0$，这条推论可在满足相同可辨识与矩条件的体系中作为校验。对本题原驱动没有把 $v$ 置零，也没有证明任一项必然有界或发散。
