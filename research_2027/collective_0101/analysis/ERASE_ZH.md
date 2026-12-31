# 删去增长个数的模式后，真实涨落从哪里回来

原三维 M1，$V=R^3,\ D=1/V,\ a=.18\sqrt3,\ 0\le\beta=-\tau\le.234$，零外场，物理尖球。处理[年末交接第 3.3 节](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/FINAL_HANDOFF_ZH.md)指出的漏洞。逐个删去一个实坐标时，同一个集体变量仍可藏在其余几个坐标里。这里可以同时删去整个第一壳、前任意固定个壳，甚至随盒长增长的一片频带。余下模式按原样读取，不放大振幅，不从新模型抽样。先给有限盒误差，再说明何时能保留临界涨落的全量和相位。

## 1. 路径估计

用归一 Haar 平均定义复 Fourier 系数。$m=E X_0$ 是真实均值，$u=X-m,\ z=E\|X\|^2$，记
$$
 c_p=E|u_p|^2,\qquad
 g=\max_p\left(\sqrt{c_p}\ \vee\
    \|(X^2)_p-z{\bf1}_{p=0}\|_{L^2(\mu)}\right).
$$
平方场频率取到 2。$B$ 为含零、对取反封闭的任意保留频率集合，$n=|B|$ 即实维数，$s=\max_{p\in B}\sqrt{c_p}$。记
$$
 x=P_B u,\qquad Y=X-x=m+(I-P_B)X,\qquad
 d_k=9|k|^2+z/6-\beta .
$$
$Y$ 把被删块全部置为其无条件均值。$m,z$ 是两个总体常数。由[真稳态热下界](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/CLOCK_GAP_ZH.md)，充分大盒 $1.04/6<d_k<C$。定义仅含剩余模的力和因果响应
$$
 F_k=[a|\nabla Y|^2-Y^3/18]_k^c,\qquad
 J_k(t)=\int_0^\infty e^{-d_k r}F_k(t-r)\,dr,\qquad k\in B.
$$
上标 $c$ 指减实际期望。过去时序来自双边真稳态，删除只作用于读出，未钳制原动力学。

**主界。** 置 $b_1=ng+n^{3/2}s$。对任意 $T\ge0$、每个 $k\in B$，
$$
 E\sup_{0\le t\le T}|u_k(t)-J_k(t)|
 \le C(1+T)\left[\sqrt D + s b_1\right].                         \tag{1}
$$
若 $\sup_{p\in B}\|u_p\|_{L^4(\mu)}\le K_0 s$，令 $b_2=n\sqrt g+n^{3/2}s$，则
$$
 \left\|\sup_{0\le t\le T}|u_k(t)-J_k(t)|\right\|_2
 \le C_{K_0}(1+T)\left[\sqrt D + s b_2\right].                    \tag{2}
$$
常数独立于模式数、频带形状、盒长和质量。式 (1) 没有 Binder 比或慢时钟假设。式 (2) 用的是相对于块内最大标准差的四矩条件。

若 $V s^2\to\infty$ 且 $g\to0$，可以取 $n\to\infty$ 足够慢使 $b_1\to0$。从含零和第一壳的块开始，若其中已有超热涨落，则可向外增加完整球壳直到 $n=o(g^{-2/3})$，此时 (1) 对块内最大尺度的相对误差仍趋零。有上述四矩界时取 $n=o(g^{-1/2})$ 即充分。若 $g$ 不趋零，有子列在某个移动波数上出现原场或平方场的宏观方差。这里没有假定有限盒平移不变性能排除它。

## 2. 证明

固定时刻逐态保留同一低块振幅。原漂移 $b=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2$，$K=-\Delta$。在真实 $X$ 处反向展开到 $Y$，得
$$
 \begin{aligned}
 du_k&=(-d_k u_k+F_k+R_k^c)dt+\sqrt{2D}\,dW_k,\\
 R_k&=\left[-(X^2-z)x/6+X x^2/6-x^3/18
       +2a\nabla X\cdot\nabla x-a|\nabla x|^2\right]_k .            \tag{3}
 \end{aligned}
$$
这里 $W_k$ 的复括号率为 1，零模实。$b(Y)$ 的线性部分在 $B$ 上是常数，漂移中心化用 $Eb(X)=0$。所有乘积只在最后取保留输出系数。特别是 $X^2$ 的差频可以在原球外，未提前截断。

使用全场能量 $Z=\|X\|^2$ 的真稳态尾界。由[整块估计第 2 节](../collective/BLOCK_ZH.md)的指数 Lyapunov 计算，任意固定 $j$ 有 $E[(1+Z)^j;Z\ge22]\le C_j e^{-cV}$。同一计算在 $Z\ge22$ 上将任意多项式吸收进指数余量即可。另 $D\le C s^2$，对零模用长度 1 的终端热平移得分及 $E\|Db(X)1\|^2\le C$ 即得，见[旧证明第 1 节](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/SNAPSHOT_ZH.md)。

(3) 中第一和第四项各至多 $n$ 个乘积。第一项用每个平方场系数的二范数 $\le g$，第四项的梯度杀掉均值，物理乘子不超过 1。逐项用 Cauchy，总一范数至多 $C n g s$。其余三项的单个输出逐态有上界
$$
 C\big[1+\sqrt n(\|X\|+\|x\|)\big]\|x\|^2 ,
$$
因 $\|x\|_\infty\le\sqrt n\|x\|$，$\|\nabla x\|\le\|x\|$。在 $Z\le22$ 用 $E\|x\|^2\le n s^2$，补集用上面指数尾。故 $\|R_k^c\|_1\le C s b_1$。四矩版中，平方场单系数由 $|(X^2)_p|\le Z$、二矩及同一尾界给 $\|(X^2)_p^c\|_4\le C\sqrt g$。一次系数同理。再用 $\|\|x\|^2\|_2\le nK_0^2 s^2$，得 $\|R_k^c\|_2\le C_{K_0}s b_2$。

将 (3) 从无穷过去用确定积分因子积分。$u_k-J_k$ 是 $R_k^c$ 的指数卷积加同一真实噪声的指数卷积。前者的窗口最大值由起点绝对值和窗口内 $|R_k^c|$ 积分控制，后者在每个长度 1 的时段由鞅最大不等式给二范数 $C\sqrt D$，再分段求和。此处不需二者独立。即得 (1)–(2)。

## 3. 对整条频谱与集体非高斯机制的约束

记 $M_{v,w}$ 为中心化过程的双边交叉谱测度，$M_v$ 为自谱，总质量是等时方差。令 $\eta=(Vs^2)^{-1/2}+b_2$。在 (2) 下，谱矩阵半正定和分割 Cauchy 得
$$
 \|M_{u_i,u_j}-M_{J_i,J_j}\|_{\rm TV}
 \le C_{K_0} s^2\eta(1+\eta),\qquad i,j\in B .                        \tag{4}
$$
可直接取任意时滞或任意收缩频带。$M_{J_k}=M_{F_k}/(d_k^2+\omega^2)$。所以当 $\eta\to0$，块内达到最大量级的任一坐标，其全部归一谱必须由**不含被删块任何随机坐标**的力重现。单个时刻的一份快照不能直接计算这个因果卷积。

再取仅用于比较的平稳 Gaussian 剩余场，匹配 $Y-m$ 的全部真实时空二点函数，按其自身期望中心化力，得到 $M_{J_k}^{\rm G}$。因为 $k\in B$，三次项的内配对剩下一根 $k$，而这根已删。二次与三次正交。由 Wick 配对和 $\sum_p c_p\le C$，
$$
 M_{J_k}^{\rm G}(\mathbb R)\le C\left(
 \sum_{p+j=k} c'_p c'_j +\sum_{p+j+l=k} c'_p c'_j c'_l\right)
 \le C\sum_{p\notin B} c_p^2,\qquad c'_p=c_p{\bf1}_{p\notin B}.
$$
若 $\sum_{p\notin B} c_p^2=o(s^2)$，(4) 对角行中的 $M_{J_k}$ 可以换成真实剩余场力谱减去全部纯二点配对的有号谱，误差只多 $o(s^2)$。该差只含至少一组三至六阶连通相关。这条件例如由 $\max_{p\notin B}c_p=o(s^2)$ 蕴含，但并不自动成立。

只知 (1) 时也有结论。若 $E|u_k|\ge c_*s$ 且 $(V s^2)^{-1/2}+b_1\to0$，则 $\liminf E|J_k|^2/s^2\ge c_*^2$。在同一 Gaussian 小量条件下，纯二点配对依然不足。此时不能把 (4) 当成已证。

**边界。** 无论删去多少坐标，剩余场都按真稳态运行，可以由被删块持续驱动。该定理排查是否需要更广泛的非线性相关，并未证明原方程无法建立这些相关。$g$、四矩和 Gaussian 小量条件均已显式列出，不作为 Gate D 的新增验收前提。
