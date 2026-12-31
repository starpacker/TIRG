# R111 的真实静态磁性响应与非零模式反馈

承接主线 [R111](https://github.com/starpacker/TIRG/blob/ace94b77aca83b5c1e8bf2c54c492b834b7f84d9/final_20261231/ROUND_111_MAGNETIC_RESPONSE_WARD/REPORT_ZH.md)、[真实均方场定理](../fixed_bias/ENERGY_ZH.md) 及同目录条件投影报告。原 M1，$R$ 充分大，$D=1/V$，$n=DN$，$\beta=-\tau\in[0,.234]$，$a=.18\sqrt3$，球形保留投影 $P$。取 $q=X_0=\int X$，$\mu$ 为实际稳态。$Z=\int X^2,\ z=E Z$，$J=\int|\nabla X|^2$，$e_0=1$。为免与 R111 中主动向量的记号混淆，本文以 $\beta$ 表示负裸质量的大小。

**结果。** 固定盒先取长时间，可将 R111 的乘性噪声、四次漂移组合响应完全写成一个体积一致有界的非零模式核与真实灵敏度的配对。额外给出三个磁性通道的联合 Gram 约束，证明这三个核在大盒中一致线性独立。该约束仍允许特定的实际灵敏度与其中一个核正交，因而不能替代符号证书。纯解析与确定性代数检查，无新物理积分、确认集或外驱动试验。

## 1. 消去时间端点，保留固定盒顺序

令 $P_t$ 为原半群，$u_t=\partial P_t q$，$0\le\zeta\le1$，定义
$$
 \psi_\zeta=\int_0^\infty e^{-\zeta t}P_t(q-E q)\,dt,\quad
 v=\partial\psi_\zeta,\quad v_0=\langle v,e_0\rangle,\quad
 w=v-v_0e_0 .
$$
$\zeta=0$ 是先在固定盒取极限得到的静态一阶因果响应，不声称与热力学极限可交换。记 $\mathcal R(C)=E C\psi_\zeta$，使用 R111 中的 $R_F,R_2,R_a$ 与 $\mathcal R_{\rm op}$，并令 $R_\tau=\mathcal R(-X\cdot\partial)$。特别地 $R_F=E v_0$。

上述积分在固定盒存在。由同目录 CONDITIONAL_OBSTRUCTION_ZH.md 式 (11)，场坐标的 $H^1(\mu)$ 单位球在远处的平方质量一致趋零，局部由正光滑密度和 Rellich 紧性得到 $H^1(\mu)\hookrightarrow L^2(\mu)$ 紧嵌入。因此固定盒有某个正的 Poincaré 常数，反证时极限是导数为零、均值为零且模长为一的函数，矛盾。由稳态平方恒等式，$P_t(q-Eq)$ 的二范数指数下降，$\int_t^\infty E\|u_s\|^2ds$ 同样指数下降。真实共同度量的能量式给
$$
 \tfrac12 M'(u_t)\le\beta M(u_t)-.935D E\|\partial u_t\|_{\rm HS}^2,\qquad
 M(u)=E\langle u,(I-.065K)u\rangle .
$$
从 $[t-1,t]$ 平均再用该不等式，得 $M(u_t)$ 指数下降，接着在每个单位区间积分可得 $\int_j^{j+1}E\|\partial u_t\|^2dt$ 指数下降。这些速率允许依赖盒长。故 $v$ 在场坐标 $H^1$ 中收敛，R111 的各个漂移与 Hessian 配对也收敛，因为固定盒各阶矩有限。可先对有限上限 $T$ 积分，端点在上述范数中消失。

利用 $L\psi_\zeta=\zeta\psi_\zeta-(q-Eq)$，R111 两个 Ward 关系成为
$$
 R_2=6+6(\beta-\zeta)R_F,
 \qquad 18R_a=2nR_F+(\beta+\zeta)R_2+\mathcal R(\mathcal R_{\rm op})-z.
$$
于是
$$
 \boxed{\quad
 18R_a=C_\zeta R_F+\mathcal R(\mathcal R_{\rm op})+6(\beta+\zeta)-z,
 \qquad C_\zeta=2n+6\beta^2-6\zeta^2.
 \quad} \tag{1}
$$
第二个式子中 $\beta+\zeta$ 来自二次平移的右端 $\zeta R_2$，第一个式子中则是 $\beta-\zeta$。这一点决定了修正项的符号。

## 2. 用对角半群的真实伴随消去零模

定义三个非零模式场
$$
 B=PX^2-Ze_0,\qquad A=P|\nabla X|^2-Je_0,\qquad X_c=X-qe_0 .
$$
由漂移在常数方向的导数，$v_0$ 的精确方程是
$$
 (\zeta-L+Z/6-\beta)v_0=1-\langle B,w\rangle/6. \tag{2}
$$
令 $\mathcal K_t$ 为 ENERGY_ZH.md 的零模标量 Feynman–Kac 半群。取实际 $L^2(\mu)$ 伴随，定义
$$
 g_h=\int_0^\infty e^{-\zeta t}\mathcal K_t^* h\,dt
     =(\zeta-L_\mu^*+Z/6-\beta)^{-1}h .
$$
仅需 $h=1,J,-q$。这三者的 $g_h$ 对固定有限 $p>1$ 在 $L^p(\mu)$ 一致有界。确实，ENERGY_ZH.md 给出 $\mathcal K_t$ 在共轭指数的统一指数衰减，R108 给出 $h$ 的所有固定阶矩。下文只需有限多个指数。$\mathcal K_t$ 是正算子，故 $g_1,g_J\ge0$，没有在此假设原响应有符号。特别地由稳态路径 Jensen，
$$
 E g_1\ge\int_0^\infty e^{-(\zeta+z/6-\beta)t}dt
 =1/(\zeta+z/6-\beta)\ge1/3,
$$
其中 $z/6-\beta>0$ 来自真实均方场定理，$z\le12$ 来自径向估计。

由 (2) 得
$$
 E h v_0=E g_h-E\langle g_h B,w\rangle/6 . \tag{3}
$$
使用伴随是必要的。为直接说明 (3) 的适用性，可先对 $\int_0^T e^{-\zeta t}u_tdt$ 写 (2)，右边多 $-e^{-\zeta T}u_{T,0}$。固定有限 T 时用带杀灭的 Itô 公式再令辅助时间趋于无穷，余项由 $\mathcal K_t$ 的二范数衰减消失。最后 $T\to\infty$，由第 1 节和 $\|g_hB\|_{L^2(\mu\times dx)}\le C$ 取极限。此法无须给 $L_\mu^*$ 假设可逆表达式。

写 $\langle\!\langle f,g\rangle\!\rangle=E\langle f,g\rangle$。所有共同核为
$$
 \begin{array}{c|c|c}
 i & b_i & k_i\\ \hline
 F & E g_1 & -g_1 B/6\\
 a & E g_J & A-g_J B/6\\
 \tau & E g_{-q} & -X_c-g_{-q} B/6
 \end{array}
$$
由定义和 (3)，有
$$
 \boxed{\quad R_i=b_i+\langle\!\langle k_i,w\rangle\!\rangle,\qquad i=F,a,\tau.\quad} \tag{4}
$$
还可代入 (1) 得
$$
 \begin{aligned}
 \mathcal R(\mathcal R_{\rm op})
 &= b_*+\langle\!\langle k_*,w\rangle\!\rangle,\\
 b_*&=18 b_a-C_\zeta b_F-6(\beta+\zeta)+z,\qquad
 k_*=18 k_a-C_\zeta k_F .
 \end{aligned} \tag{5}
$$
因此整个混合残差不再需要单独控制乘性噪声的 Hessian。对所有这些指标，
$$
 |b_i|+\big(E\|k_i\|^p\big)^{1/p}\le C_p
 \quad(1<p<\infty),\qquad
 |\mathcal R(\mathcal R_{\rm op})|\le C(1+\|w\|_{L^2(\mu\times dx)}).
$$
空间内层是二范数，$p$ 用于状态。证明只用 $P$ 的二范数收缩、$J\le Z$、$\int|\nabla X|^4\le9\int X^4$、R108 及 $g_h$ 的矩。特别地 $|R_F|\to\infty$ 必有
$$
 \frac{E\langle g_1 B,w\rangle}{R_F}\longrightarrow-6.
 \tag{6}
$$
这给出一个实际的有号非零模式必要反馈，同时 $|R_F|$ 发散强制 $\|w\|_{L^2(\mu\times dx)}$ 至少同比增长。式 (3)–(4) 对 R111 无折扣有限时间原式也成立，只需取 $\zeta=0$ 的核、将 $w$ 换成有限积分的非零分量，将每个 $b_i$ 换成 $E[g_h(1-u_{T,0})]$。式 (5) 的有限时版本另应保留 R111 式 (4) 的两项端点修正。

## 3. 三个真实反馈核在大盒上一致线性独立

令 $\mathsf G_{ij}=\langle\!\langle k_i,k_j\rangle\!\rangle$，指标为 $(F,a,\tau)$。则存在与 $R,\beta,\zeta$ 无关的常数
$$
 c I\ \le\ \mathsf G\ \le\ C I,\qquad c>0. \tag{7}
$$
上界已证。难点是 $g_h$ 本身可依赖全部场，不能把它们视为常数再用固定协方差。下面以三个内球频带同时测试来处理。

### 3.1 一维热坐标给出五次行列式的小球界

取 $p_1=(.18,0,0)$、$p_2=(0,.35,0)$。在物理频率球内取三个实偶光滑卷积乘子 $\Gamma_i$，中心分别为 $\pm 2p_1,\pm 2p_2,\pm p_1$。各符号在中心半径 $.03$ 内为 1，半径 $.05$ 外为零，绝对值不超过 1。它们均杀掉空间常数。令
$$
 \mathsf M(X,y)=\big(\Gamma_i B(y),\,\Gamma_i A(y),\,\Gamma_i X_c(y)\big)_{i=1}^3 .
$$
这里第 $i$ 行按括号内的三列排列。保留 $X$ 与原方程的精确球投影，仅在证明中对观测测试。以 $\nu=\mu\times dy$ 为联合概率，有 $\int\|\mathsf M\|_{\rm HS}^2d\nu\le C$。还要证明
$$
 \nu(|\det\mathsf M|\le u)\le C u^{1/5}. \tag{8}
$$

取整数向量 $j_1,j_2$ 分别为 $R p_1,R p_2$ 的轴上最近整数，令 $C_L=[-L,L]^3\cap\mathbb Z^3$，$L=\lfloor .005 R\rfloor$，$M=(2L+1)^3$。对充分大 R，四组频包 $\pm j_1+C_L,\pm j_2+C_L$ 互不相交且全部保留。写其并为 $\mathcal U$。取点 $y$ 处实单位向量
$$
 e_y(x)=(4M)^{-1/2}\sum_{k\in\mathcal U}\exp(i k\cdot(x-y)/R).
$$
保持正交余场固定，代入 $X=X^\perp+\sqrt D Y e_y$。行列式为关于 $Y$ 的至多五次多项式。五次项只由前两列的二次项与第三列的一次项组成。对 $i=1,2$，在 $\Gamma_i$ 内，$e_y^2$ 及 $|\nabla e_y|^2$ 仅有第 i 组同号包的自乘。不同包的和差、同一包的反号相加都落在支撑外。因此
$$
 \Gamma_i(e_y^2)(y)=M/2,\qquad
 \Gamma_i(|\nabla e_y|^2)(y)=-(M/2)|j_i/R|^2,\qquad
 \Gamma_i e_y(y)=0.
$$
第二个等式来自每个包对内积 $-k\cdot l/R^2$ 求和，偏移量在对称小立方体上的均值为零。第三行 $\Gamma_3 e_y(y)=\sqrt M$。故行列式五次系数的绝对值恰为
$$
 (DM)^{5/2}\left||j_2/R|^2-|j_1/R|^2\right|/4\ge c_1>0.
$$
这里 $DM\to .01^3$。由平移正交性，同目录 GRADIENT_UPPER_ZH.md 第 1 节的 score 计算给
$$
 \int E I_y\,dy\le D E\|S\|^2/(4M)\le C,
$$
$I_y$ 为 $Y$ 的条件 Fisher 信息。五次多项式的绝对值不超过 $u$ 时，到某个复根的距离至多 $(u/c_1)^{1/5}$，实轴上的总长度至多 $10(u/c_1)^{1/5}$。将条件密度上界 $\sqrt{I_y}/2$ 积分，即得 (8)。不要求条件密度逐个余场有统一上界。

### 3.2 允许状态依赖的线性组合

任取实单位三向量 $d=(d_F,d_a,d_\tau)$，写
$$
 g_d=d_Fg_1+d_ag_J+d_\tau g_{-q},\qquad c_d(X)=(-g_d/6,d_a,-d_\tau)^T.
$$
由 $E g_1\ge1/3$ 和全部 $g_h$ 的四矩一致有界，
$$
 E|c_d|^2\ge c_2>0,\qquad E|c_d|^4\le C_2 .
$$
第一式可用 $|d_F|/3\le|E g_d|+C(|d_a|+|d_\tau|)$ 直接证明。取 $U$ 足够大且 $u$ 足够小，由 (8)、$\mathsf M$ 的二矩和 Cauchy，
$$
 \int_{\|\mathsf M\|_{\rm HS}\le U,\ |\det\mathsf M|\ge u}
          |c_d(X)|^2d\nu\ge c_2/2
$$
对全部单位 d 成立。在此事件上最小奇异值至少为 $u/U^2$。系数 $c_d$ 只依赖 X，故空间乘子与其交换。于是
$$
 3E\left\|\sum_i d_i k_i\right\|^2
 \ge\int|\mathsf M c_d|^2d\nu
 \ge(c_2/2)(u/U^2)^2.
$$
这证明 (7)。同时说明即使对三个核只保留上述三个固定内部频带，它们仍有严格的联合下界。此结论关于响应核，不直接断言 $w$ 在这些频带有相同下界。

## 4. 不假设响应符号的必要检验

令 $b=(b_F,b_a,b_\tau)^T$ 仅在本节表示三个有界偏移，$R=(R_F,R_a,R_\tau)^T$ 在本节的向量式中表示响应。由 (4)、(7) 与 Hilbert 正交投影，得到精确预算
$$
 \boxed{\quad (R-b)^T\mathsf G^{-1}(R-b)\le E\|w\|^2.\quad} \tag{9}
$$
左边是实现这三个有号配对所需的非零模式最小平方范数。固定 $0<\zeta\le1$，由稳态平方恒等式与 Cauchy，右边至多 $\chi_q/(4\zeta)$，$\chi_q=V\operatorname{Var}_\mu q$。这没有将涨落直接等同于响应。

取任意有界实斜率 $\sigma$，包括 R111 讨论的质量中心移动系数。若沿某列大盒与折扣有 $|R_F|\to\infty$ 且 $(R_a+\sigma R_\tau)/R_F\to0$，则由 (4) 必须同时有
$$
 \frac{\langle\!\langle k_F,w\rangle\!\rangle}{R_F}\to1,\qquad
 \frac{\langle\!\langle k_a+\sigma k_\tau,w\rangle\!\rangle}{R_F}\to0.
$$
记 $k_L=k_a+\sigma k_\tau$，$k_F^\perp=k_F-
 k_L\langle\!\langle k_L,k_F\rangle\!\rangle/\|k_L\|_{L^2(\nu)}^2$。由 (7) 投影系数一致有界且 $k_F^\perp$ 不退化，故
$$
 E\|w\|^2\ge\frac{(1-o(1))|R_F|^2}{\|k_F^\perp\|_{L^2(\nu)}^2}. \tag{10}
$$
对 $\sigma=0$，这是 R111 所需的主动磁性抵消代价。若另有质量混合，不能仅要求残差与 $C_\zeta R_F$ 反号，须按 (10) 计入相应方向。

还有一条关于罕见全场的限制。任取状态事件 $E_R$，若 $\mu(E_R)\to0$ 且 $\|w\|_{L^2(\nu)}=O(|R_F|)$，那么由第 2 节的高阶矩和 Hölder，全部 $E[\mathbf1_{E_R}\langle k_i,w\rangle]=o(|R_F|)$，含组合残差核。若主导磁性信号只能来自概率趋零的状态，则必须有 $\|w\|_{L^2(\nu)}/|R_F|\to\infty$。这不排除单个状态内的空间集中。

**边界。** 这些是确定性恒等式、非退化性与必要能量条件。尚未证明真实 $w$ 违反 (9) 或 (10)，也没有证明 $\chi_q$ 与 $R_F$ 同时发散。三个反馈核线性独立不能代替与特定 $w$ 的配对符号，故本篇没有判定磁性抵消是否发生。脚本 check_response_ward.py 只做代数与频包几何复核。
