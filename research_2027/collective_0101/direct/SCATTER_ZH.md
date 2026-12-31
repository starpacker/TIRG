# 真实集体扰动不能避开任何正密度的 Fourier 模集合

原三维 M1，固定 $a=.18\sqrt3$，$0\le\beta=-\tau\le.234$，零外场，物理尖球和热浴均不变。结论适用于任意平稳边缘的两份真实解，下面用[单噪声耦合](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/ONE_NOISE_ZH.md)应用到易感度。关键是检验**两次真实热增量与割线的联合符号**。不取无穷体积的尖球投影，不要求球面附近的能量先趋零，也不需要对任意频带假定 $L^4$ 乘子界。

## 1. 判据与范围

$V=R^3, D=1/V$，空间为边长 $2\pi R$ 的三维周期盒，$dy$ 是概率 Haar 测度。$U=\{k\in R^{-1}\mathbb Z^3:|k|\le1\}$，$P$ 为其正交投影，$K=-\Delta$。设 $X,Y$ 均从原不变律出发，服从
$$
 dX=b(X)dt+\sqrt{2D}\,dW,\qquad
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2 .
$$
两边缘驱动都是共同滤过下的标准实 Brownian 运动，差的括号迹率一致有界，包含只置换一个适应噪声通道。取某实规范 Fourier 坐标 $e$，可以逐盒不同，可为零模。选 $s=s_R>0$ 满足 $Vs^2\to\infty$。在长度 $L_R\to\infty$ 的窗口中，令 $S$ 为起点已知的标量，$|S|\le1$，定义
$$
 v=S(X-Y)/s,\qquad
 A=(X+Y)/2,\quad C=(X-Y)/2,\quad W_*=A^2+C^2/3 .
$$
假设窗口 $[0,L_R]$ 上
$$
 \fint_0^{L_R} E\|v_t\|^2 dt\le H<\infty,\qquad
 \inf_{0\le t\le L_R} E\langle e,v_t\rangle\ge m>0 .                 \tag{1}
$$
**定理。** 对任意固定 $\rho>0$，有
$$
 \boxed{\quad
 \liminf_{R\to\infty}\ 
 \inf_{B=-B\subset U,\ |B|\ge\rho V}
 \fint_0^{L_R} E\|P_B v_t\|^2dt>0 .
 \quad}                                                            \tag{2}
$$
$B$ 为确定性频率集合，可以随盒而变，可由期望能量排序选出，不限制连通性、光滑性或距球面的位置。等价地，对每个 $\rho>0$，除去至多 $\rho V$ 个频点，其余各点的时间平均 $E|v_k|^2$ 都至少为 $c_\rho/V$，从而时间平均真实二阶差 $E|(X-Y)_k|^2$ 至少为 $c_\rho s^2/V$。这里复 Fourier 系数成对计数。该下界不是单点的 $c s^2$，也不声称不带差的每个高频易感度发散。

**与深负质量直接对接。** 令 $u=\langle e,X\rangle$，$s^2=\operatorname{Var}_\mu u$。若 $Vs^2\to\infty$，$\liminf E|u-Eu|/s>0$，且每个固定时间的均方位移为 $o(s^2)$，可选 $L_R\to\infty$ 足够慢使 $[0,L_R]$ 上这一小量一致。确实平稳增量二范数具有次可加性且至多 $2s$，对 $0\le t\le H_0$ 用 $\|u_t-u_0\|_2\le\|u_{t+r}-u_0\|_2+\|u_r-u_0\|_2$ 并在 $r\in[0,1]$ 平均即可。照[原扰动构造第 2 节](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/INFINITE_ZH.md)，取充分晚的终点，按终点梯度置换一个通道，截取末尾 $L_R$，以窗口起点的两读数差的符号为 $S$。条件正交给终点 $E|u_X-u_Y|\ge E|u-Eu|-o(s)$，两边缘慢化给 (1) 第二式。于是对于这种耦合，若任一正密度子集的两解差能量为 $o(s^2)$，则**整个全场差的能量除以 $s^2$ 必须趋向无穷**。若全场放大倍数有界，(2) 则迫使共同扰动进入任意正密度集合。本结论不要求 $s\to0$。

## 2. 割线的弱漂移估计

反设沿一列 $B$ 有 (2) 左边的能量趋零。以下空间场范数无下标时为 $L^2(dy)$。在窗口首四分之一取确定时刻 $t_0$ 使 $E\|v_{t_0}\|^2\le4H$。下文混合 $p$ 范数 $\|\cdot\|_{[p]}$ 按 $dy$、概率、时间积分再除以 $L_R$ 计算，时间在 $[t_0,L_R]$ 或其子段上，有限的内部时间平移也可用。对任意空间测试 $f$ 定义
$$
 Q_t^* f=(-9K+\beta)f-W_* f/6-2a\operatorname{div}(f\nabla A).
$$
割线的精确弱方程为
$$
 d\langle f,v_t\rangle=\langle Q_t^* f,v_t\rangle dt+
                         \langle f,dN_t\rangle,\quad f=P f,\qquad
 \operatorname{tr}\,d[N]_t/dt=O(1/(Vs^2))=o(1).                 \tag{3}
$$
时间固定测试可在增量等式得到后随机选择，此时最后一项理解为配对已发生的噪声增量。

对每个 $Z=X,Y$ 有 $E\int Z^4+E\|b(Z)\|^2\le C_0$，由[原四矩能量估计](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_hypo/ROUGHNESS_ZH.md)第 2 节。所有固定阶空间导数有相应界，使用带外光滑延拓卷积即可。令 $w=(I-.12K)^{-1}v$。由 (3) 对 $\langle v,w\rangle/2$ 作 Itô，沿割线积分 [R153 式 (1)](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) 的三个非负项，用 (1)、首端及 $N$ 的迹界得
$$
 \|v\|_{[2]}+\|Z w\|_{[2]}+\|w\nabla Z\|_{[2]}
                          +\|Z\nabla w\|_{[2]}\le C_0 .
$$
这里沿割线的平方平均至少是两端平方和的 $1/6$，主动配方中 $\nabla v$ 由带宽控制，最后一项用 $\|\nabla(Z w)\|\le2\|Zw\|$。因而写
$$
 \langle Q_t^* f,v_t\rangle=\int (D_0 f + D_1\cdot\nabla f)dy,
 \qquad \|D_0\|_{[4/3]}+\|D_1\|_{[4/3]}\le C_0 .               \tag{4}
$$
线性与主动项分部到 $v$，三次项用
$\int W_*fv=\int W_*fw-.12\int\nabla(W_* f)\cdot\nabla w$，
再用前述混合二矩和四矩。该式允许一般 $f$，仅 (3) 要求 $P f=f$。尤其不对 $P D_0$ 作 $L^{4/3}$ 范数的乘子假设。

## 3. 可任意逼近的有界随机测试

设 $t$ 为当前时刻，$\eta=\sqrt{D/h}(W_{t+h}-W_t)$。给定过去，它在保留场空间上是协方差 $D I$ 的高斯。设 $E_0$ 是保留空间内任意实子空间，$J_t$ 是由过去给出的从保留空间到 $E_0$ 的线性映射，$\|J_t\|_{\rm op}\le C$。还给定由过去确定的从 $E_0$ 到保留空间的线性算子 $L_t$，满足 $E\|L_t\|_{\rm HS}^2\le C V$。以下构造对每个固定 $\epsilon>0$ 给出 $f=f_t(\eta)\in E_0$，使
$$
 \begin{gathered}
 E\|f-J_t\eta\|^2\le\epsilon^2,\qquad
 |f|+|\nabla f|+|Kf|+(X_t^2+Y_t^2)|f|\le C_\epsilon,\\
 f\ \text{和}\ L_t f\ \text{条件中心化},\qquad
 E\int (|L_t f|^4+|\nabla L_t f|^4)dy\le C_\epsilon .
 \end{gathered} \tag{5}
$$
所有界与 $t,h,R,E_0$ 一致。先正交投影到 $L_t$ 的右奇异值 $\le M$ 的子空间 $E_1$，均方损失至多 $C^2 D E\|L_t\|_{\rm HS}^2/M^2$。再在 $E_1$ 内对投影结果 $f_1$ 作凸集最近点投影，要求
$$
 (1+X_t(y_i)^2+Y_t(y_i)^2)|f(y_i)|\le B_0
$$
于固定足够细的空间网格，共 $O(V)$ 点。这些有限维映射可测，例如用谱投影和对网格超限平方的凸罚逼近。网格条件给 (5) 的逐点界，因为 $f$ 与 $(1+X_t^2+Y_t^2)f$ 的带宽至多 3，在固定物理带宽上由平滑卷积得 $\|\nabla g\|_\infty\le C\|g\|_\infty$，取网格直径足够小即可。两次投影都是奇的、非扩张的。故 $L_t f$ 每个空间点值及一阶导数作为标准高斯变量的函数有一致 Lipschitz 界 $CM\sqrt{D|U|}$，给出条件四矩界。

说明第二次投影的误差。给定过去，$f_1(y_i)$ 的方差至多 $C_1$。由对称高斯条带不等式，所有网格条件同时成立的概率 $p$ 至少为各单条件概率之积。其简证为逐次添加条带。沿该条带的法线分解标准高斯，已有对称凸集的切片高斯质量是偶且对数凹的函数（Prékopa 边缘不等式），故随法向坐标绝对值下降，与新条带指示函数协方差非负。若 $g$ 为标量标准高斯，由此
$$
 E[-\log p]\le\sum_i E\left[-\log\Pr_g
 \left\{|g|\le\frac{B_0}{\sqrt{C_1}(1+X_t(y_i)^2+Y_t(y_i)^2)}\right\}\right]
     =o_{B_0\to\infty}(V).
$$
这是体积一致的，因为每个点的四矩一致有界，$B_0\ge1$ 时被积量至多为常数加 $\log(1+X_t^2+Y_t^2)$。条件距离 $d=\|f_1-f\|$ 作为标准高斯的函数有 Lipschitz 常数 $C\sqrt D$，且 $\Pr(d=0\mid\mathcal F_t)=p$。高斯浓缩的左尾和方差界给出
$E[d^2\mid\mathcal F_t]\le C^2D(1+2\log(1/p))$。
先选 $M$，再选 $B_0$ 即得 (5)。

## 4. 第一次提取热系数

写 $K_F(y)=\sum_{k\in F} e^{i k\cdot y}$ 为任意对称频率集合的核，$*$ 表示 Haar 卷积。定义两个**确定性**核
$$
 T=D K_B K_U,\qquad T_j=D K_B\partial_j K_U .
$$
它们及其任意固定阶导数均有一致一范数界，由 Cauchy 和带宽即得。对空间标量 $z$，定义
$$
 B_t^* z=-\tfrac13 A_t(T*z)-2a\sum_j\partial_j(T_j*z).
$$
以下先证
$$
 E\int \nu(t)\langle v_t,B_t^* z\rangle dt\longrightarrow0 .          \tag{6}
$$
积分可在任意内部区间用非负光滑时间密度 $\nu$，总质量至多 1。为明确 (6) 的统一含义，允许将许多这样的积分相加或再平均。每个积分的 $z$ 在该时间段之前已知、整段冻结、$|z|\le C$。密度确定性，叠加后的密度以 $C/L_R$ 为上界，叠加后的绝对导数以 $C/L_R$ 为上界，总积分质量及总变差有界，且支撑与窗口端点 $t_0,L_R$ 有固定正间距。界可依赖这组固定条件。第二次提取时将用许多重叠的固定短窗。

取小 $h>0$，$1<r<2$，$s'=t+rh$，对 $r$ 用固定光滑概率密度 $\ell$，支撑紧含于 $(1,2)$。下文 $\mathbb E_*$ 表示包括上述初始时间权、$r$ 及概率的集成。应用 (5)，取
$$
 E_0=\operatorname{Ran}P_B,\qquad
 J_t\eta=f_0=P_B(z\eta),\qquad L_t=P Q_t^*|_{E_0} .
$$
$L_t$ 的 Hilbert–Schmidt 界直接对 $B$ 中实基逐项用四矩、带宽及 $\|P\|\le1$。由 (3) 在时间 $s'$ 积分分部，
$$
 \mathbb E_*\langle v_{s'},Q_{s'}^*f\rangle=o_R(1)
                       \qquad (h,\epsilon\text{ 固定}).
$$
确实 $f$ 在 $t+h$ 后固定，噪声项期望为零，时间分部只剩 $P_B v_{s'}$ 配对 $f$ 和 $\ell'/h$，由反设消失。另一方面，
$$
 |\mathbb E_*\langle v_{s'},Q_t^* f\rangle|\le C_\epsilon h+o_R(1).
$$
减去 $v_t$ 时其期望为零，增量由 (3)、(4) 和 (5) 对 $P Q_t^* f$ 的界控制。虽然 $f$ 可依赖增量，(3) 在此是向量积分等式，噪声项对整个增量用 Cauchy 及其小迹界，未把未来测试放入适应随机积分。

令 $\eta_r=\sqrt{D/h}(W_{s'}-W_t)$。我们有
$$
 A_{s'}-A_t=\sqrt{2h}\eta_r+R_A,\qquad C_{s'}-C_t=R_C,\qquad
 \|R_A\|_{[2]}+\|R_C\|_{[2]}\le C h+o_R(1),
$$
同样适用于有限阶空间导数，因真实漂移二矩有界且两边缘的噪声差迹率为 $O(D)$。下文用的混合范数包括 $r$ 权重。记
$$
 L=-A_t\eta_r f/3-2a\operatorname{div}(f\nabla\eta_r).
$$
则
$$
 \lim_{h\downarrow0}\limsup_R
 \left|\mathbb E_*\langle v_{s'},L\rangle\right|=0
                       \qquad (\epsilon\text{ 固定}).               \tag{7}
$$

这里须验证展开余项，因为没有 $X^6$ 一致矩。取 $G$ 为 $R_A^2+R_C^2$ 对正的局部缓降核卷积后开平方，核取 $c(1+|y|^2)^{-5}$ 的物理周期化，按 Haar 归一。则 $\|G\|_{[2]}\le C h+o_R(1)$，$|\nabla G|\le C G$ 且 $|R_A|+|R_C|\le C G$，最后一式由光滑带宽延拓核与加权 Cauchy 得出。取光滑截断 $\theta=\theta(G/M_0)$，$G\le M_0$ 时为 0，$G\ge2M_0$ 时为 1，$M_0\ge1$。在 $1-\theta$ 上，展开 $Q_{s'}^* f-Q_t^*f-\sqrt{2h}L$ 的二范数至多 $C_\epsilon(1+M_0)h+o_R(1)$。所用事实是 $A_t f,C_t f$ 有界，$R_A^2,R_C^2$ 在该域可由 $C M_0 G$ 控制，$\eta_r^2$ 有界于混合二范数，主动项只含 $R_A$ 的一二阶导数。混合平方交叉项可直接用两个平方之和。

在 $\theta$ 上，支撑的混合测度至多 $C h^2/M_0^2+o_R(1)$。$\theta v_{s'} Q_{s'}^* f$ 中的三次项对 $\theta f$ 用 (4) 的三次分部，因 $|\nabla\theta|\le C$，配对至多 $C_\epsilon\sqrt{h/M_0}+o_R(1)$。线性和主动项分别用 $v_{s'}$ 二矩、场导数四矩得同样界。$\theta v_{s'}Q_t^* f$ 的三次项直接用 (5) 的有界性，其余同上。$L$ 的混合四矩一致有界，用 $A_t f$ 有界即可。所以将两个已证漂移配对之差除以 $\sqrt{2h}$，先送 $R\to\infty$、再 $h\downarrow0$、最后 $M_0\to\infty$ 得 (7)。

将 (7) 的 $f$ 换成 $f_0$，记对应 $L$ 为 $L_0$。误差在 $\mathbb E_*$ 配对中为 $o_{\epsilon\downarrow0}(1)$，一致于 $h,R$。因 $f-f_0$ 及其一阶导数混合二范数为 $O(\epsilon)$，各固定高阶矩由高斯 Lipschitz 一致有界（此处用 $f$ 本身而非 $L_t f$ 的 Lipschitz 性），故插值得八范数趋零。配对另三因子取 $v_{s'}$ 二范数、$A_t$ 四范数和热增量八范数即可。

给定 $\mathcal F_t$，$E_t L_0=B_t^* z$，因为 $E_t[\eta_r(y)\eta(x)]=D K_U(y-x)$。还需证明
$$
 \left|\mathbb E_*\langle v_{s'},L_0-E_t L_0\rangle\right|
       \le C h+o_R(1) .                                            \tag{8}
$$
这次对 $P(L_0-E_tL_0)$ 仍能使用 (3)–(4)。验证所需的四矩如下。任取 $p,q$ 为 $\eta_r,f_0$ 及其至二阶空间导数之一，条件于过去，各自是有限高斯向量的线性像，其输出场的协方差算子范数至多 $C D$，逐点方差至多 $C$。于是 $pq-E_t(pq)$ 的协方差算子范数也至多 $C D$。确实把 $p(x),q(x)$ 写成标准高斯输入沿 $a(x),b(x)$ 的投影，对任意实 $g$，
$$
 \operatorname{Var}_t\int g p q
 \le2\left\|\int g(x)a(x)b(x)^\top dx\right\|_{\rm HS}^2
 \le C D\int g^2 .
$$
第二步用 $a$ 所定线性算子范数和 $b$ 的逐点长度。中心二次高斯型的四矩至多为方差平方的常数倍，直接对称化并对角化即可。因而对 $P(L_0-E_tL_0)$ 及其一阶导数，在 $y$ 点的条件四矩至多为
$$
 C\left[D\int
  (|K_U(y-x)|^2+|\nabla K_U(y-x)|^2)(1+A_t(x)^2)dx\right]^2 .
$$
这在空间积分及期望后由 $D|U|=O(1)$、四矩和 Jensen 一致有界。(8) 由减去 $v_t$ 后用 (3)–(4) 得出。

因此在 (7) 先用 (8)，再送 $\epsilon\downarrow0$，得 $\mathbb E_*\langle v_{s'},B_t^* z\rangle$ 在同样的 $R,h$ 极限下为零。把 $A_t$ 换为 $A_{s'}$ 的代价为 $O(\sqrt h)+o_R(1)$。随后将时刻换元至 $s'$，只平移了确定时间权，因 $z$ 在整段冻结，导数界与 (1) 及场二矩使代价 $O(h)$。这就得到 (6)。此处无需假定 $v$ 在尖球边界有体积一致的时间正则性。

## 5. 第二次提取与矛盾

在 $[t_0,L_R]$ 中间一半取固定形状的光滑概率密度 $\nu(t)$，尺度为区间长度。重新引入 $h,r,s',\eta,\eta_r$，仍按上一节取值和记平均，$e$ 为 (1) 中实方向。用 (5) 选出 $t+h$ 时已知的有界测试 $z$，
$$
 E_0=\operatorname{Ran}P_{|p|\le2},\qquad J_t\eta=z_0=e\eta,
 \qquad L_t=P B_t^* .
$$
(5) 在固定带宽 2 也成立，网格对应取带宽 4。$T,T_j$ 及导数的一范数界和 $A_t$ 的二矩给 $E\|L_t\|_{\rm HS}^2\le C V$。于是对每个固定 $h,\epsilon$，
$$
 \mathbb E_*\langle v_{s'}, B_{s'}^* z\rangle=o_R(1).
$$
这是 (6) 的重叠窗情形，对每个 $t$ 在 $(t+h,t+2h)$ 上冻结 $z$，用密度 $h^{-1}\ell((s'-t)/h)$，再按 $\nu(t)$ 平均。叠加绝对导数界的常数可以依赖此次固定的 $h$。另一方面，由 $P B_t^* z$ 条件中心化和 (5) 再用 (3)–(4) 得
$$
 |\mathbb E_*\langle v_{s'},B_t^* z\rangle|\le C_\epsilon h+o_R(1).
$$
两式相减，主动项完全消去，余下 $-(A_{s'}-A_t)(T*z)/3$。$T*z$ 一致有界，故不用展开平方的截断，立刻得到
$$
 \lim_{h\downarrow0}\limsup_R\left|
 \mathbb E_*\langle v_{s'},\eta_r(T*z)\rangle\right|=0 .
$$
由 (5)、插值和 $T$ 的卷积界可再用 $z_0$ 取代 $z$，误差随 $\epsilon\downarrow0$ 趋零。对 $\eta_r(T*z_0)$ 的中心部分原样用 (8)，因为 $T*(e\eta)$ 仍是协方差算子范数 $O(D)$、点方差一致有界的高斯场。余下的均值恰为
$$
 E_t[\eta_r(T*(e\eta))]=(D K_U T)*e=\lambda_{B,e}e,
 \qquad
 \lambda_{B,e}=D^2\sum_{p\in B}\#\{j\in U:k-p-j\in U\},
$$
其中 $k$ 为 $e$ 的波矢，核偶对称使两实相位系数相同。每对 $p,-p$ 至少一个满足 $|k-p|\le\sqrt2$，此时两个单位球的交叠含半径 $1-1/\sqrt2$ 的球，无论球心位置，充分大盒内格点数至少 $cV$。零频也满足条件。故 $\lambda_{B,e}\ge c\rho$，与 (1) 的 $m>0$ 矛盾，证毕。

## 6. 适用边界

本证明取真实方程、同一段真实序列和两个相继噪声增量。它允许全部尖球边界上的能量存在，排除了有界放大分支将真实两场差局限在稀疏频率集合内的可能。与只要求最外一层壳有能量不同，任何固定正比例的频率集合都不能集体失去这一分量。证明未给出足以压过裸质量的总能耗系数，也没有排除在付清广泛频率响应后仍由低模共同维持临界涨落。无界全场放大分支同样未被排除。不能据此判定 Gate D 通过或原模型无临界点。
