# 第二深点，首壳每个共轭对的真实体积幂

固定 $\beta=-\tau=.234$，原三维 M1、半径 1 尖球、$a=.18\sqrt3$、零外场。取 $B_j$ 为某坐标轴的一对第一壳共轭频标，即同轴实正余弦两维。给定的是余下**全部**坐标的一帧，包括零模及另两轴。写 $P_j=P^{\rm snap}_{B_j}$。下列结论对三轴各自成立，常数对充分大盒统一。

$$
 \boxed{\quad
 \Delta_{B_j}\le C\chi_{B_j}
 \le C'\left[1+V^{1/5}P_j^{4/5}\right].
 \quad}                                                            \tag{1}
$$

与[零模结果](../analysis/GROWTH_ZH.md)、[真实轨道幂界](../gradient/NOLOG_ZH.md)合用，令 $B$ 为零模加整个第一壳，$P_{\rm sum}=P^{\rm snap}_{\{0\}}+\sum_{j=1}^3 P_j$，则 (1) 也适用于把左侧换成 $\Delta_B,\chi_B$、右侧换成 $P_{\rm sum}$。这是因为 $\chi_B$ 正好是四块易感度之和。$P_{\rm sum}\ge P_B^{\rm snap}$，不允许把较大信息集给出的预测方差换成全部七个坐标一起删除后的值。后一情形有[整块对数界](LOG_ZH.md)。

主要步骤是在真实长窗内，允许每一帧按完整场另选最不利的正弦相位。先在原场的单点得分不等式中加入低频相位和两个真实振幅，再对空间角度作积分。全程不假设相位独立或均匀随机。

## 1. 实际割线

令 $L$ 投影到 $B_j$，$y=LX,\ Y=(P-L)X$，由平移不变性 $E_\mu y=0$。定义
$$
 W=X^2-Xy+y^2/3,\qquad
 \ell(X)=\min_{v\in{\rm ran}\,L,\ \|v\|=1}\int v^2 W .
$$
空间积分取概率 Haar 平均。$W=(X-y/2)^2+y^2/12$ 非负。我们证明对任意完整初态 $x$，充分大 $R,T$ 时
$$
               E_x\fint_0^T \ell(X_t)dt>1.42>6\beta .                \tag{2}
$$
对任意单位 $v$，选相位使 $v=\sqrt2\cos\theta,\ u=\sqrt2\sin\theta$，$\theta$ 为该轴的宏观角度加相位。写 $c=\int Xv,\ d=\int Xu$，则 $y=cv+du$。$v^2$ 及 $y$ 依赖同一角坐标，不能分别替成角平均。

## 2. 终端得分可带宏观系数

沿违反 (2) 的 $R,T\to\infty$ 序列，去掉固定烧入段，在均匀终时、噪声、空间平均中取子列极限，记为尖括号。由[单帧界](FRAME_ZH.md)，可用 $z=\langle X^2\rangle\le7.25$，$Q=\langle X^4\rangle\le134.125$，且 $\|X\|^2>7.25$ 的概率及其上任意固定次 $\|X\|$ 矩指数小。烧入段的丢弃不增大 $\langle\ell\rangle$ 的极限上界。

用[任意初态长窗热平移](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)第 2 节。为完整说明记号，写 $k$ 为物理波数模平方，$\int_* h=4\pi\int_0^1 w^2 h(w^2)\,dw$，$G=\langle|\nabla X|^2\rangle$。每壳取热平移形状参数 $\omega>0$ 和得分权 $a_k>0$，定义
$$
 \begin{aligned}
 I&=\{(\omega+9k-\beta)^2+(\omega+9k-\beta)z/3+Q/36+4a^2 kG/3\}/(4\omega),\\
 J&=\int_*a_k,\quad g=\int_* k a_k,\quad
 \mathcal B=\int_* a_k^2 I/J^2,\qquad \mathcal H=2g-\int_* k a_k^2 I.
 \end{aligned}
$$
$\mathcal B,\mathcal H$ 按 $(1,z,Q,G)$ 编号 $0,1,2,3$。由上述证明的三次与二次平均恒等式以及热得分配方，
$$
 \langle X^3\rangle=18aG+18\beta\langle X\rangle,\quad
 G\ge\mathcal H,\quad
 (1-C_0)Q+162\mathcal H+C_0z^2
 \le18(4\pi/3)+18\beta z+18a g\langle X\rangle,\quad C_0=a^2/8.       \tag{3}
$$

对固定相位取有界单点测试 $f(X(r),\theta(r),c,d)$，后两个参数先截断到 $[-2.75,2.75]$。允许有限个此类测试 $f_i$，各配一个随全场变化的权 $\pi_i(X)\ge0$，和为 1，$\|\partial_X\pi_i\|\le C(1+\|X\|)$。对光滑有界且导数有界的测试，热得分配方给
$$
 \left\langle\sum_i\pi_i[2\partial_1 f_i-f_i^2]\right\rangle
                        \le\mathcal B .                              \tag{4}
$$
验证时用同一得分场 $U=D\sum_\nu a_{k_\nu}\xi_\nu e_\nu$，$D=1/V$，$E[\xi_\nu F]=E\partial_\nu F$。在 $\langle U\pi_i f_i\rangle$ 中直接求导第一参数产生 $J\langle\pi_i\partial_1 f_i\rangle$。对权的导数项为
$D E\langle f_i,\sum_\nu a_{k_\nu}e_\nu\partial_\nu\pi_i\rangle_{\rm space}$，绝对值至多 $C D(1+E\|X\|)$。对两个振幅的导数同理，因为相应梯度范数至多 1。误差在极限消失。用 $\sum_i\pi_i(f_i-U/J)^2\ge0$ 即得 (4)。下文的振幅分片线性测试可用平滑逼近或弱导数，均在固定网格下完成。先固定平滑尺度及有限相位数，再取大盒长窗极限。

## 3. 四次势与空间角度

取 $\gamma=.21,\ b=.46,\ z_*=3,\ \rho=.68,\ t_1=-.35,\ t_2=-.5$。令
$$
 r=(\mathcal B_3-18ab-162\gamma)/(1-\mathcal H_3),\qquad
 E_0=\mathcal B_0+18(4\pi/3)\gamma+r\mathcal H_0+C_0\gamma z_*^2.
$$
脚本验证 $r+162\gamma<0$，$E_0<-.96165$。取
$$
 p_1=18\beta b-18a\gamma g,\quad
 p_2=-\mathcal B_1-18\beta\gamma-r\mathcal H_1+2C_0\gamma z_*,\quad
 p_3=-b,\quad p_4=-\mathcal B_2+(1-C_0)\gamma-r\mathcal H_2 .
$$
写 $P_4(w)=\sum_{j=1}^4p_j w^j$。由 (3) 和 $z^2\ge2z_* z-z_*^2$ 消元得 $\mathcal B+\langle P_4(X)\rangle\le E_0$。具体地加上 $\gamma$ 倍 (3) 最后一式的非负剩余及 $(-r-162\gamma)(G-\mathcal H)$，即消掉全部内部矩。

对给定角度与两个振幅构造势
$$
 \mathcal P_{\theta,c,d}(w)=P_4(w)+\rho v^2 w^2+
         [(t_1-\rho v^2)c v+(t_2-\rho v^2)d u]w .
$$
空间上精确有
$$
 \int\mathcal P_{\theta,c,d}(X)
    +(\rho/2-t_1)c^2+(\rho/6-t_2)d^2
          =\int P_4(X)+\rho\int v^2 W.                               \tag{5}
$$
这里用了 $\int v^4=3/2,\ \int v^2 u^2=1/2,\ \int v^3u=0$ 以及两个振幅的投影恒等式。若振幅被截断，(5) 只在 $\|X\|^2>7.25$ 才可能有误，误差至多 $C(1+\|X\|^2)$，可忽略。

## 4. 连续覆盖的整数证书

联合运行 [check_pair_frame.py](check_pair_frame.py) 和 [pair_riccati.cpp](pair_riccati.cpp)，同目录还需 [check_terminal.py](check_terminal.py)。命令为 Python 加 -B 参数执行 check_pair_frame.py，需 g++ 支持 C++17，可选 OpenMP。Python 用有理区间算术，C++ 只用整数，临时编译物随检查结束自动清除。壳参数用 384 个等宽半径壳，在中点选
$\omega=\sqrt{(9k-\beta)^2+(9k-\beta)\,3/3+16/36}$ 向下截至八位，$a_k=2/(9k-\beta+\omega+3/6)$ 同样向下截位。

**节点。** 每圈 192 个等分角点，$c,d$ 在 $[0,2.75]$ 取步长 $1/4$，共 27648 个节点。负振幅用 $\cos,\sin$ 单独反射得到相同的角平均。具体地，将相应三角函数符号翻转，把 $c,d$ 换成正数。反射只排列角点，在零振幅公共边可将两套证书作等权平均以保持测试连续，或在负振幅网格直接沿用反射后的节点并在公共边统一使用正侧节点。两种符号的真实势在公共边相同。脚本角度取值先约化到第一象限，再用 Taylor 多项式与显式余项夹住。

每个节点的四个系数用整数除以 $S=2^{21}$ 表示，与真实值的误差各至多 $2/S$。在 $[-8,8]$ 取步长 $1/256$，构造连续分段线性 $f$，节点取值为整数除以 $S$。程序逐格验证
$$
             2 f'-f^2+\mathcal P_{\rm rounded}\ge E_{\rm node}
$$
的两个端点，并扣除二阶插值误差。具体用 $|\mathcal P_{\rm rounded}''|\le184$，其费用为 $184 S/(8\cdot256^2)=736$ 个单位，另扣一个单位覆盖节点取整，格内用 $-f^2$ 凹性。$f$ 从零开始，末端非正，区间外取零，末端跳跃的分布导数非负。实际势在 $|w|\ge8$ 大于 32，因 $|p_1^{\rm node}|\le15,\ |p_2^{\rm node}|\le2,\ |p_3|\le1/2,\ p_4\ge.19$（四个界可用精确系数或其舍入值），而 $E_{\rm node}\le32$。故系数误差只在内部支付
$\epsilon_c=(2/S)\sum_{j=1}^4 8^j$。网格搜索只用来寻找候选值，每个下界均再完整核验一次，不要求离散搜索单调。程序中 $|f|\le100$，整数平方与端点式的绝对值均低于 $10^{17}$，多项式分子用有符号 128 位整数。若端点候选越界则直接判失败。

**节点之间。** 对 $f$ 和节点下界作三线性插值，$-f^2$ 的凹性仍保同向。势的非恒定系数关于 $c,d$ 仿射。角度上线性和二次系数的二阶导数绝对值分别至多 $33,4\rho$，前者由 $v^3=(3\cos\theta+\cos3\theta)/\sqrt2$ 和 $v^2 u=(\sin\theta+\sin3\theta)/\sqrt2$ 得到。因此角度误差在平均后至多
$$
 \epsilon_a=(2\pi/192)^2(33\cdot2.7+4\rho\cdot7.25)/8 .
$$
这里 $\langle |X|\rangle\le\sqrt{7.25}<2.7$，且相位权逐帧和为 1。沿角度空间积分，插值下界等于各角点下界的算术平均。给 (5) 左侧添加的两个振幅平方项，凸二次插值误差至多
$\epsilon_b=(2\rho/3-t_1-t_2)/64$。测试函数的跳跃可先在 $w$ 上作紧支光滑卷积，再用四矩去平滑。所有振幅网格和相位权在此极限前固定。

核验证书中最小的角均下界加两个振幅平方项为 $E_{\min}>.05338$，出现在 $(c,d)=(.75,0)$。故由 (4)–(5)
$$
 \left\langle\sum_i\pi_i\int v_i^2 W\right\rangle
 \ge (E_{\min}-\epsilon_c-\epsilon_a-\epsilon_b-E_0)/\rho
 >1.4347 .
$$
相位可先取任意有限网，权取 $\pi_i\propto\exp(-L_0\int v_i^2 W)$，其梯度符合第 2 节要求。再令 $L_0$ 足够大，误差至多相位网点数的对数除以 $L_0$。最后令相位网充分细，因相位导数至多 $C\|X\|^2$，额外误差任意小。这与 $\langle\ell\rangle\le1.42$ 矛盾，得到 (2)。

## 5. 体积幂

用 (2) 构造矩阵权。沿原流令 $M=LWL/6$，$\dot U_t=-M(X_t)U_t,\ U_0=I$。有
$\|U_T\|^2\le\exp(-\int_0^T\ell(X_t)dt/3)$。$\sqrt\ell$ 是一致 Lipschitz 函数，因为它是各固定单位方向上
$\|(v(X-y/2),vy/\sqrt{12})\|$ 的下确界，线性映射的范数一致有界。故固定时间窗内 $\sqrt{\fint_0^T\ell}$ 对条件 Brownian 位移的 Lipschitz 常数至多 $C_T/\sqrt V$，均值平方和二阶矩相差 $O_T(1/V)$。因此由 (2) 对固定充分大 $T$ 有 $e^{2\beta T} E_x U_T^\top U_T\preceq I/2$。后续完全用[七模证明](SEVEN_ZH.md)第 5、6 节，注意 $W$ 是 $X$ 与 $Y$ 间的真实三次割线，梯度余项仍为 $O(R^{-1}(1+\|X\|)\|y\|)$。得到
$S^2\le C(p\|F\|_{L^2}+pS+D)$，其中 $S^2=\chi_{B_j}/V,\ p^2=P_j/V,\ F=Lb(Y)$。代入[真实轨道幂界](../gradient/NOLOG_ZH.md)式 (2) 的 $\|F\|_{L^2}^2\le C(S^2+p^{6/5})$ 后用 Young 不等式即得 (1)。同理[整块短窗证明](../analysis/BLOCK_SPEED_ZH.md)的位移界适用于本共轭对，因为 (2) 已对每帧的最小方向给了下界。
