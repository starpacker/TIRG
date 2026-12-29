# 硬球投影三次力的逐时控制与内界面三阶条件矩

**结论。** 继承原固定物理驱动族的径向尾条件。下文在真实主动稳态证明，任意多项式长时间窗内，生成元使用的 $\Pi\psi^3$ 的空间二范以任意多项式高概率一致有界。常数不带 $\log R$。由此对实际低历史中一类中心化三阶乘积得到物理归一化后的 $O(pJ/\sqrt R)$。这是原解析内界面的一项，未控制固定物理 UV 外球面或整片方向 KL。

使用[协作者的径向尾与标度桥](https://github.com/starpacker/TIRG/commit/11d267b0c02708de03bf3da086434c47d0f0ec64)及[最新的内界面平均和三次力时间积分](https://github.com/starpacker/TIRG/commit/aaa01168abc055178d492b2d36684b8046f66d64)。下文的 $R$ 是截断指标，未用它替代独立测量的 $\xi$。

## 1　前提与定理

取 $R≥3$。空间体积归一，实 $L^2$ 内积。球投影 $\Pi$ 的维数 $N\le C V$，$V=R^3$，实正交基的平方和恒为 $N$。使用协作证明的物理时间 $s=R^2t_{\rm eng}$、$\psi=X/\sqrt R$，
$$
 d\psi=[F(\psi)-A(\psi)]ds+dZ,\qquad Z=\sqrt{2/V}\,W,\quad
 A(x)=c\Pi x^3,\quad \Phi(x)=\tfrac c4\int x^4,\quad A=\nabla\Phi .
$$
$W$ 是该有限实空间上的标准布朗运动。$c=\tilde u/6$ 一致有正下界和有限上界。$F=-(K_{\rm phys}+\tilde r)x+\tilde g\Pi|\nabla_{\rm phys}x|^2$，系数有界，物理最高频率有统一上界。可有二范一致有界的恒力。实际需要两个条件。

1. 在每个固定 $L^4$ 球，$\|F(x)\|_2\le C$ 且 $\|F(x)-F(y)\|_2\le C\|x-y\|_4$。导数在带限输入上用光滑延拓的有界卷积核，乘积用 Hölder，最外层只用 $\Pi$ 的二范收缩。
2. 真实稳态对任何固定多项式时窗有 $\Pr(\sup\|\psi\|_4^4>z)\le {\rm poly}(V)\exp(CV-c_0Vz)$，$z$ 足够大。此为协作径向势尾的直接用法。若只有固定窗版，可用平稳与并界覆盖。

**定理。** 对固定 $D,L>0$ 存在独立于 $V$ 的 $C_{D,L}$，
$$
 \Pr\{\sup_{0\le t\le V^D}(\|\Pi\psi_t^3\|_2+\|F_t-A_t\|_2)>C_{D,L}\}
 \le C_{D,L}V^{-L}. \tag{1}
$$
对任意 $0\le W_*\le1$，$E W_*=h\ge V^{-B}$，每个固定 $d>0$ 有
$$
 E\, W_* \sup_{0\le t\le V^D}
 (1+\|\Pi\psi_t^3\|_2+\|F_t-A_t\|_2)^d \le C_{B,d,D}h . \tag{2}
$$
$W_*$ 可以依赖全路径和读出。若没有质量下端，右侧可取任意固定 $L$ 下的 $C_{d,D,L}(h+V^{-L})$。不能删掉 $\Pi$ 推出未投影的局部六阶矩。

## 2　保留 Itô 迹和四次势的凸性余项

固定终点 $t$，令 $a=t-s$，$0<s\le1$，横线表示 $[a,t]$ 时间平均。冻结 $B=F(\psi_t)$。写
$$
 U_r=A(\psi_r)-B,\qquad f_r=F(\psi_r)-B,\quad
 K(s)=\overline{\|U\|^2},\qquad
 D_\Phi(y,x)=\Phi(y)-\Phi(x)-\langle A(x),y-x\rangle .
$$
无下标的范数为二范。令 $T_r=3c(N/V)\|\psi_r\|^2$，$\mathcal M=\int\langle A(\psi_r),dZ_r\rangle$，$\Delta Z=Z_t-Z_a$。对 $\Phi$ 应用 Itô 公式，再代数地减去线性倾斜。$B$ 不进入随机积分。利用 $\psi_t-\psi_a=s(-\bar U+\bar f)+\Delta Z$ 得
$$
 K=\langle U_a,\bar U\rangle+\overline{\langle U-U_a,f\rangle}
  +\bar T-\frac{D_\Phi(\psi_t,\psi_a)}s
  +\frac{\mathcal M_t-\mathcal M_a-\langle A_a,\Delta Z\rangle}{s}.
$$
由 $sK'=\|U_a\|^2-K$，把上式乘以二并配方，有精确等式
$$
 \begin{aligned}
 sK'={}&\overline{\|U-U_a-f\|^2}-\overline{\|f\|^2}
 -2\bar T+\frac{2D_\Phi}s\\
 &-\frac2s\{\mathcal M_t-\mathcal M_a-\langle A_a,\Delta Z\rangle\}. \tag{3}
 \end{aligned}
$$
只利用 $D_\Phi\ge0$ 会将常数迹项按 $ds/s$ 累积。下文用场幅较小部分的真实布朗位移付清它。此处按振幅划分，与傅里叶低模投影不同。


## 3　共同高概率事件

将稳态窗左端向过去延长 $k+2$ 个物理时间单位，$k=\lceil\log_2\log(eV)\rceil+2$。这只用平稳性。以下在扩展区间上，以 $1-O(V^{-L})$ 的概率取共同事件，常数可以依赖 $D,L$。令 $\delta=V^{-16}$，$s_0=V^{-1/4}$。先在 $\delta$ 网格对上工作，数量至多为 $V$ 的固定幂。

- 径向尾给 $\sup\|\psi\|_4\le C$。由 $\|x\|_\infty\le\sqrt N\|x\|_2$ 及带限估计 $\|x\|_\infty\le C V^{1/4}\|x\|_4$，粗略有 $\sup\|A\|\le C V^{1/4}$。后一带限估计用稍大频球上光滑延拓的卷积核，以其 $L^{4/3}$ 范得出。
- 对所有相距不超一的时刻，$\|Z_t-Z_r\|_\infty\le C|t-r|^{1/4}\sqrt{\log V}$。在每个单位窗用二进格点。固定空间点的增量方差至多 $C2^{-j}$，每层以 $C2^{-j/4}\sqrt{\log V}$ 作门槛，并界后对更细层求和。空间按最大频率取足够密的 $O(V)$ 个格点，带限一阶导数的上确界在归一化环面坐标下至多 $CR$ 乘函数上确界，故网格控制连续空间。
- 对网格对 $s_0/2\le s\le2$，$\|\Delta Z\|_2\le C\sqrt s$，$\|\Delta Z\|_\infty\le C\sqrt{s\log V}$，并且
$$
 \frac{|\mathcal M_t-\mathcal M_a|+|\langle A_a,\Delta Z\rangle|}{s}
 \le C V^{-1/4}s^{-1/2}\sqrt{\log V}.
$$
前两项由高斯平方和及空间并界。对鞅在离开固定四范球时停下，窗口二次变差至多 $Cs V^{-1/2}$，由指数鞅得出。内积项用初端适应性和高斯条件尾。后面还需 $\sup_{a\le r\le t}\|Z_r-Z_a\|\le C\sqrt s$。在相同网格上对所有间距应用二范高斯界，再用上条连续估计在 $\delta$ 内延拓即可。
- 设 $H=s^{-1/8}$，$w(x)=\min(x^2,H^2)$。对上述网格对，一致有
$$
 \int w(\psi_a)(\Delta Z)^2\ge
 (2Ns/V)\int w(\psi_a)-Cs H^2\sqrt{\log V/V}.
$$
给定初端，矩阵 $\Pi w\Pi$ 正半定，迹为 $N\int w$，算子范至多 $H^2$，平方的迹至多 $NH^4$。对特征值 $\lambda_i$ 和独立标准正态 $g_i$，负向对数矩母函数 $\log E\exp[-z\sum\lambda_i(g_i^2-1)]\le z^2\sum\lambda_i^2$，直接优化与并界。无需对不同窗口假设独立。

最后两条延拓到连续端点 $s_0\le s\le1$，允许在鞅比和最后一条除以 $s$ 后的误差中添加 $O(V^{-1})$。具体地，长度至多 $2\delta$ 内，停下的鞅由同一指数鞅最大界在每个网格小窗控制为 $O(V^{-1/4}\sqrt{\delta\log V})$。$\psi$ 的二范改变量至多 $C(V^{1/4}\delta+\delta^{1/4}\sqrt{\log V})$，$A$ 在该四范球内的二范 Lipschitz 常数至多 $C\sqrt V$，因为 $\|x^3-y^3\|_2\le C\|x-y\|_\infty$。截帽 $w$ 对场的 Lipschitz 常数为 $2H$，对 $s$ 的改变量至多 $Cs^{-5/4}\delta$。用 $\|\Delta Z\|_\infty\le C\sqrt{\log V}$ 与 $s^{-1}\le V^{1/4}$ 即可吸收。

## 4　中长时距 $V^{-1/4}\le s\le1$

在包含 $[t-1,t]$ 的当前窗上记 $M=1+\sup\|A\|$，仍待逐层改进。取 $x=\psi_a$，$z=\Delta Z$，$d=\psi_t-x-z$，则 $\|d\|\le CsM$。点态四次函数记作 $\phi(q)=cq^4/4$。其凸性余项 $d_\phi$ 非负，可以只取权 $\alpha=\min(1,H^2/x^2)$，$x=0$ 取一。在 $x+z$ 取切线，
$$
 D_\Phi(\psi_t,x)\ge\int\alpha\{d_\phi(x+z,x)
                       +[\phi'(x+z)-\phi'(x)]d\}.
$$
纯噪声部分首项为 $(3c/2)\int w(x)z^2$。因 $\int(x^2-w(x))\le C/H^2$，由上节它至少为 $sT_a-Cs/H^2-Cs H^2\sqrt{\log V/V}-O(s/V)$。四次项非负，三次项绝对值至多 $C\|x\|_2\|z\|_\infty^2\|z\|_2\le Cs^{3/2}\log V$。

在交叉项中 $\|\alpha x^2 z\|_2\le H^2\|z\|_2$，其余可用 $\|x\|_2\|z\|_\infty^2+\|z\|_\infty^2\|z\|_2$。直接使用后一个上确界会积出对数。因此在这两步使用下列更强噪声界：
$$
 \|z\|_6\le C\sqrt{s},\quad
 \int |x||z|^3\le C s^{3/2},\qquad
 \|\alpha(3x^2z+3xz^2+z^3)\|_2
 \le C(H^2\sqrt s+Hs+s^{3/2}).
$$
这里 $\alpha |x|\le H$。说明第一式的一个初等证法。在每个固定空间格点，$z/\sqrt s$ 为方差有界高斯。令 $Q=\int(z/\sqrt s)^6$。球核 $K_N(x,y)=\sum_i e_i(x)e_i(y)$ 有 $\int\!\int K_N^2=N$。Wick 展开两个六次方的协方差，至少有两条交叉配对，故 $\operatorname{Var}Q\le C/V$。高斯多项式 $Q-EQ$ 阶不超 6，任意固定偶数 $p$ 有 $E|Q-EQ|^p\le C_p(\operatorname{Var}Q)^{p/2}$。将其按 Wick 阶分解，每图跨因子收缩用逐边 Cauchy，所得上界为各核二范之积，图数只依赖 $p$。选足够大的固定 $p$ 即可对全部网格对并界，再按上节连续估计延拓。这个计算只用于布朗增量。

现在 $H^2=s^{-1/4}$，且 $|\bar T-T_a|\le C(\sqrt s+sM)$。合并给出
$$
 \bar T-D_\Phi/s\le CM s^{1/4}+C V^{-1/4}.
$$
另由强单调性
$$
 \tfrac c4\|x-y\|_4^4\le\langle A(x)-A(y),x-y\rangle
$$
和 $\sup_{[a,t]}\|\psi_r-\psi_t\|\le C(\sqrt s+sM)$，得 $\sup_{[a,t]}\|f_r\|^2\le C M s^{1/4}$。在 $s=1$，用 $\Phi$ 的 Itô 式和 $\|F\|\le C$，将 $\langle A,F\rangle$ 的一半平方吸收入耗散，便有 $K(1)\le C$。最后将式 (3) 积分，$sK'$ 的下端为
$$
 -CM s^{1/4}-C V^{-1/4}(1+s^{-1/2}\sqrt{\log V}).
$$
其负部按 $ds/s$ 在 $[s_0,1]$ 上积分至多 $CM$，故 $K(s_0)\le C M$。


## 5　细时间与逐窗迭代

在 $0<s\le s_0$，对固定终点取 $y_r=\psi_r-(Z_r-Z_t)$。这是一条普通可微曲线，$y_t=\psi_t$。有
$$
 y'=-[A(y)-B]+\tilde f,\qquad
 \tilde f=F(\psi)-B+A(y)-A(\psi).
$$
在短窗内 $\|Z_r-Z_t\|_\infty\le Cs^{1/4}\sqrt{\log V}$ 一致有界，$y$ 的四范也有界。于是
$$
 \sup_{[a,t]}\|\tilde f\|^2\le C\big[M s^{1/8}(\log V)^{1/4}
                              +s^{1/2}\log V\big].
$$
第一项由上一节的单调性替换 $\|\psi_r-\psi_t\|$ 上端为 $C(sM+s^{1/4}\sqrt{\log V})$ 得出。第二项由立方差与布朗上确界得出。定义 $\tilde K=\overline{\|A(y)-B\|^2}$，则 $\tilde K(s_0)\le 2K(s_0)+C s_0^{1/2}\log V$。对 $y$ 用式 (3) 的确定性版本，迹和随机积分均消失，凸性余项非负，故 $s\tilde K'\ge-\overline{\|\tilde f\|^2}$。右侧的绝对值在 $(0,s_0]$ 按 $ds/s$ 可积且积分至多 $CM$。让 $s\downarrow0$ 得
$$
 \|A(\psi_t)-B\|^2=\tilde K(0+)\le C M .
$$
这里没有通过对布朗路径求导来忽略随机项。

将扩展窗左端每次向右移动一个物理时间单位，令 $M_j$ 是第 $j$ 个窗上 $1+\sup\|A\|$。所有估计在同一事件成立，故 $M_{j+1}^2\le C M_j$。粗界 $M_0\le C V^{1/4}$ 经 $k$ 次迭代成为 $M_k\le C' V^{1/(4\cdot 2^k)}\le C''$。目标窗完整保留。这证明式 (1)。最后，坏事件上 $\|A\|\le C V^{1/4}\|\psi\|_4^3$，$\|F\|\le C(1+\|\psi\|_4^2)$，用径向尾、Cauchy 和足够大的失败幂得式 (2)。这是一个解析证明，常数不用于 $R=3$ 的数字表。

## 6　应用于原两电影的中心化三阶条件矩

令 $X=\sqrt R\,\psi$，$b^{\rm eng}=R^{5/2}(F-A)$。取协作者的可移动解析低频盒 $L_m$ 及高频补 $H_m$，$m$ 在长度与 $R$ 同阶的整数区间。固定有限个非零移频 $e$，令
$$
 B_m=P_{L_m}(eP_{H_m}X),\qquad
 Z_m=\|P_{\text{内界面条带 }m}X\|_2^2.
$$
条带只需有限宽度，$\|B_m\|^2\le C Z_m$，$\sum_m Z_m\le C R\|\psi\|_2^2$。取同一真实方向分支，$\pi_m$ 是给定截至当前真实低历史的条件期望。$U,W$ 为有界于一的电影标记，$E U^2\le p^2$，$E W^2\le J^2$，这里的 $J$ 是方向标记的二范，不是 JS。令 $u_m=\pi_m U$，$M_t=E[W\mid\mathcal I_t]$，其中 $\mathcal I_t$ 为截至当前的全历史。$\delta_m Z=Z-\pi_m Z$。允许标记含未来读数。两种标记在同一实际律下取矩。若由等权混合转至一个分支，二矩至多付因子二。

设 $k(t)\ge0$ 是确定的时间核，$\int k\le1$，包括原归一化快核。假定 $p,J$ 有任意固定的有限幂下端，否则保留任意负幂的加性误差。协作证明的空间 Doob 步骤在每个固定 $t$ 给 $E\max_m|u_m|^2\le4p^2$，无须对 $m,t$ 交换滤过。故
$$
 \sum_m\int k E[u_m^2\|\delta_m B_m\|^2]
 \le C R\int k E[\max_m u_m^2\|\psi\|_2^2]\le C R p^2.
$$
选择一个 $m$ 使左侧对应单项至多 $Cp^2$。可合并有限个确定性核、方向或标记，选择一个共同的解析切面。它由期望选取，不能按电影逐条选择。

这里的漂移是物理正向漂移这一场函数。平稳性可转移其单时刻矩，含稳态得分的真倒向漂移需另外处理。对 $b_m=P_{L_m}(F-A)$，由式 (2) 有
$$
 \int k E[(\delta_m M_t)^2\|\delta_m b_m\|^2]\le C J^2.
$$
具体地以 $W_*=(\delta_m M_t)^2/4$ 和 $\pi_m W_*$ 分别使用式 (2) 的加性误差版。由 Jensen，$E[W_*\|\pi_m b_m\|^2]\le E[(\pi_m W_*)\|b_m\|^2]$，而 $E W_*\le J^2/4$。因此能处理真实中心化项与漂移的相关性。最后在时间与概率联合测度下用一次 Cauchy，
$$
 \boxed{\int k E\left|u_m\,\pi_m\!\left[
  (\delta_m M_t)\left\langle\frac{\delta_m B_m}{\sqrt R},
                           \delta_m b_m\right\rangle\right]\right|
 \le \frac{CpJ}{\sqrt R}.} \tag{4}
$$
将 $b_m$ 换成物理投影三次力或者其有界算子像，证明相同。若原式只中心化了 $B_m,M_t$，保留未中心化的 $b_m$，上述第二个估计只需第一项。这里利用的是对乘积一侧的稀有权一致矩界，单靠三个变量各自的二矩不够。

**量纲检查。** 对工程时间核 $e^{-\kappa R^2(t_0-t)}$，若两腿直接写 $B_m$ 和 $P_{L_m} b^{\rm eng}$，即还原了 $\sqrt R$ 和 $R^{5/2}$ 两个因子，核积分只带回 $O(R^{-2})$。裸估计于是为 $O(R^{1/2}pJ)$。当它来自物理交叉观测量 $R^{-1}\int eL_mH_m$ 的相应项，才回到 $O(R^{-1/2}pJ)$。若有额外工程系数，必须重新核对。式 (4) 不适用于把 $k$ 随路径或切面任意改变的情况。

## 7　仍缺什么

本结论处理生成元实际投影力和可移动内界面。物理 UV 外球面不能用 $m$ 平均。原始硬截断外的 $\psi^3$ 也没有由式 (1) 得到二范界。低历史之间的有符号反馈、固定外界面、所有路径项的权重匹配和临界信号非零下端仍须单独证明。不能把该条件矩估计写成完整 $Jp$ 主导性，或将 $R$ 的一项幂直接当作 $\xi$ 的信息指数。

