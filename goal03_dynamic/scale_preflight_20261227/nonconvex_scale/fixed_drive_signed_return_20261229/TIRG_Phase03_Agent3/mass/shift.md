# 固定条数 Fourier 坐标给定其余整场后的平移下界

这一步强化 phase.md 式 (11)，去掉两处对数。结论适用于原三维 M1 的真实连续稳态，可以给定任意其余**同一时刻**的模。用到的 $R^{-2}$ 仅为证明中的 Brownian 区间，物理相机的帧距没有变化。不能把给定其余模的单帧结论直接用于给定其余模连续历史的条件律。

## 1　结论

采用原工程尺度 $L=\Delta+b\cdot\nabla$，$b=-(K+r_R)X-(u/6)P\phi^3+aP|\nabla_x\phi|^2$，$K_k=9|k|^2, |r_R|\le C R^2, u=R/3, |a|=.02\sqrt{3/R}$。$P$ 是原锐球投影，$\phi$ 为 $X$ 的实 Fourier 场。记单臂稳态密度 $\rho$，$s=\nabla\log\rho$。选任意固定条数 $m$ 个实正交 Fourier 坐标组成 $x$，其余坐标 $y$，写 $X=(x,y)$。常数可依赖 $m$ 和裸参数包络，与所选动量及 $R$ 无关。

存在集合 $G$ 满足 $\Pr(G^c)\le C e^{-cR^3}$。对每个 $(x,y)\in G$ 及整个 $|q|\le\sqrt R$，有
$$
 \boxed{\rho(x+q,y)\ge \rho(x,y)
   \exp\{q\cdot s_x(x,y)-C R^2 |q|^2\}.}\tag{S1}
$$
所以 $D^2_{xx}\log\rho\succeq-2CR^2 I$ 在该集合上成立。再有某个互补坐标集合 $Y_*$，$\Pr(y\notin Y_*)\le C e^{-cR^3}$。对几乎每个 $y\in Y_*$，下列估计同时成立，
$$
 \boxed{
 E[|s_x|^2\mid y]\le C R^2,\qquad
 D_{\rm KL}(\rho(\cdot|y)\Vert\rho(\cdot+q|y))\le C R^2 |q|^2
 \quad (|q|\le\sqrt R).}\tag{S2}
$$
同一集合上，对任意 Borel 集 $A_y\subset\mathbb R^m$，
$$
 \Pr(x\in A_y\mid y)\le C R^m |A_y|+C e^{-cR^3}.\tag{S3}
$$
其中 $|A_y|$ 是实 $m$ 维体积。不要求 $A_y$ 靠近原点。沿任意随 $y$ 变化的单位向量 $l=l(y)$，还有
$$
 \Pr(|l\cdot x-d(y)|\le t\mid y)\le C R t,\qquad
 E[(l\cdot x-d(y))^2\mid y]\ge c R^{-2}.\tag{S4}
$$
这些是条件防集中界。它们没有给出真实低模在典型大于 $R^{-1}$ 的振幅尺度上的上尾集中，也不强制临界功率发散。

## 2　短区间路径平移

令 $\tau=R^{-2}$，从真实稳态启动原 SDE $dX_t=b(X_t)dt+\sqrt2\,dB_t$。固定嵌入所选实坐标的向量 $q$，置 $h_t=(t/\tau)q$。用加漂移
$$
 u_q(t)=\frac{b(X_t+h_t)-b(X_t)-\dot h_t}{\sqrt2},\quad
 Z_q=\exp\left(\int_0^\tau u_q\cdot dB_t-\frac12\int_0^\tau |u_q|^2dt\right).
$$
在 $Z_q$ 倾斜后，$X_t+h_t$ 服从原 SDE 且初态不变。故
$$
 E[Z_q\mid X_\tau=(x,y)]=\rho(x+q,y)/\rho(x,y).\tag{S5}
$$
固定盒可在离开球之前截停。倾斜后的过程到停时为原解减去确定连续路径 $h$，非爆炸，因此倾斜下在 $\tau$ 前出球的概率趋于零。去停时得到期望一及 (S5)。这里没有使用对全部 $q$ 一致的 Novikov 条件。

设 $\mathcal E=\tau^{-1}\int_0^\tau R^{-2}\int\phi_t^4\,dt$，内部积分为空间平均。由 angular 随附 thermal/score.md 第 1、4 节的能量界及时间 Jensen，$\|\mathcal E\|_p\le C$ 对 $1\le p\le c_0 R^3$ 一致。实 Fourier 腿空间上确界有界、导数至多 $CR$，因此对所选任意单位向量 $l_i$，
$$
 \begin{aligned}
 |Db\,l_i|&\le C R^2(1+\sqrt{Q}),\\
 |D^2 b[l_i,l_j]|&\le C R^{3/2}(1+Q^{1/4}),\\
 |D^3 b[l_i,l_j,l_k]|&\le C R,\qquad Q=R^{-2}\int\phi_t^4 .
 \end{aligned}
$$
导数的输出范数在全场上取。这里三次项分别用 $\|\phi^2\|_2=R\sqrt Q$ 和 $\|\phi\|_2\le\sqrt R Q^{1/4}$，主动项一阶用 $\|\nabla_x\phi\|_2\le3R\|\phi\|_2$，二阶用 $|a|R^2\lesssim R^{3/2}$。投影只取二范收缩。

按 $q$ 将随机积分分成一次、二次和三次齐次多项式 $M_1(q), M_2(q), M_3(q)$。对 $|q|\le\sqrt R$，有
$$
 \int_0^\tau |u_q|^2dt\le C |q|^2 R^2(1+\mathcal E).
$$
$M_2$ 每个系数的二次变差至多 $C R(1+\sqrt{\mathcal E})$，$M_3$ 至多常数。以 $|M_j|_{\rm coef}$ 表示系数绝对值之和。指数鞅不等式
$\Pr(|M|>t,[M]\le v)\le2\exp[-t^2/(2v)]$
加能量界给
$$
 U=C R^2(1+\mathcal E)+|M_2|_{\rm coef}+\sqrt R |M_3|_{\rm coef},
 \qquad E (U-C_1R^2)_+\le C e^{-cR^3}.\tag{S6}
$$
具体地先将 $\mathcal E$ 截至大常数，异常概率以 $p\asymp R^3$ 控制。余下两个系数阈值分别取 $R^2$、$R^{3/2}$，均得 $e^{-cR^3}$。去掉异常事件时用二矩与 Cauchy。于是逐路径 $\log Z_q\ge M_1(q)-U|q|^2$。

对 (S5) 用条件 Jensen，得到
$$
 \log\rho(x+q,y)-\log\rho(x,y)
 \ge E[M_1(q)\mid X_\tau]-V(x,y)|q|^2,\qquad V=E[U\mid X_\tau].
$$
先在有理稠密集上同时成立，再按连续性推广。左右沿相反方向把 $q$ 缩到零，可知条件一次系数恰为 $s_x$，无需对随机指数求导。$E(V-C_1R^2)_+\le C e^{-cR^3}$，所以取 $G=\{V\le 2C_1R^2\}$ 即得 (S1)。同时，对几乎全部 $(x,y)$，即使不在 $G$，也有以 $V(x,y)$ 替代 $C R^2$ 的下界。

## 3　条件化与混合矩

由 (S6) 与条件 Jensen，除去概率 $Ce^{-cR^3}$ 的互补坐标，可以同时要求 $E[V|y]\le 2C_1R^2$ 且 $\Pr(G^c|y)\le Ce^{-cR^3}$。对这样的 $y$ 用上一段含 $V$ 的下界，条件积分后线性项由 $E[s_x|y]=0$ 消失，得 (S2) 的 KL 界。对同一不等式二阶微分给 $D^2_{xx}\log\rho\succeq-2V I$，取条件期望、用 $E[|s_x|^2|y]=-E[\Delta_x\log\rho|y]$ 即得 Fisher 界。分部积分只需固定盒密度正则及尾部，可由 thermal/score.md 第 2 节的截断论证和 Fubini 得到。

对 $G$ 内的点，将 (S1) 在 $|q|\le R^{-1}$ 且 $q\cdot s_x\ge0$ 的半球上积分。条件总质量为一，故 $\rho(x|y)\le C R^m$ 在 $G$ 上成立，得到 (S3)。条件一维投影的密度导数一范不超过 $E[|s_x|\mid y]$，积分即给 (S4) 的第一式。第二式也可由 $E[(l\cdot x-d) l\cdot s_x\mid y]=-1$ 与 Cauchy 直接得到。

现取一个复模的实坐标组 $x_i$，允许 $l=l(y)$ 未归一化。对 $\||l|^2\|_2$ 至多多项式的权重，(S4) 给
$$
 E(l\cdot x_i)^2\ge cR^{-2} E |l|^2-C e^{-c' R^3}.
$$
依次取常向量、$l=\sqrt{S_j}(1,0)$、$l\cdot x_i=I_h$，沿用 phase.md 第 5 节记号。固定阶正矩多项式，单腿 $P_i\gtrsim R^{-2}$，故可吸收指数小项。对 $h=d,e$，
$$
 \boxed{E I_h^2\ge c R^{-2}
 \max_{i\ne j\in\{b,c,h\}} E S_i S_j
 \ge c' R^{-4}\max_{i\in\{b,c,h\}} P_i .}\tag{S7}
$$
特别地，$Q_0\ge 8(E I_d^2+E I_e^2)$，从而 $Q_0\gtrsim R^{-4}\max(P_b,P_c,P_d,P_e)$。同样迭代可对任何固定数量的不同腿在功率乘积中逐个移除因子，每次保持 $c R^{-2}$ 的代价。没有给定全部观测后路径上同样的结论。

## 4　固定次数的条件多项式下界

有一个不需要各因子线性出现的推论。给定任意次数至多 $n$ 的多项式 $p(x;y)$，系数可以依赖未选中坐标。取两个嵌套层次，先取 (S1) 的 $G$，再用 (S3) 的互补好集。在任一好 $y$ 上，
$$
 E[|p(x;y)|^2\mid y]\ge
 c_{m,n}\sum_{|\alpha|\le n} R^{-2|\alpha|}
 E[\mathbf1_G|\partial_x^\alpha p(x;y)|^2\mid y].\tag{S8}
$$
对 $|q|\le R^{-1}$，在 $x$ 中把左侧写为 $\int\rho(x+q|y)|p(x+q;y)|^2dx$。再对 $q$ 取球平均，并仅取 $x\in G$、$q\cdot s_x\ge0$ 的部分。由 (S1)，密度至少为 $c\rho(x|y)$。将 $p(x+q;y)$ 按 $Rq$ 在单位半球上展开，单项式 Gram 阵有严格正最小特征值，因为非零多项式不可能在开半球上恒零。这个最小值随半球方向连续，球面紧，故有一致正下端。吸收固定阶乘即得。可在复多项式实虚两部各用一次。此结论可用于带相位的低模见证，无需逐项排除多项式自身的根。

**核查边界。** 本节是连续路径解析推导，check.py 仅核对 phase.md 的有限代数。未对数值 MH 链、时间离散误差和临界校准作推论。指数尾沿用上游能量估计，无需全场 Poincaré 常数、磁化集中或被动 Gibbs 近似。

## 5　加强到原始五帧、给定读数与其余路径

以下是单独的路径版本。上一节的单帧论证不能直接改变条件集，这里重新构造保持所需条件量不变的路径平移。

从五个固定采样时刻 $t_j=jh$，$h=.004$，中选固定条数的实 Fourier 坐标与时刻对，组成 $x\in\mathbb R^m$，同一对不重复。令 $\tau=\min(R^{-2},h/3)$。取平稳段 $[-\tau,4h+\tau]$；额外两段只用于证明，不增加相机时刻。取三角形函数
$$
 \lambda_j(t)=(1-|t-t_j|/\tau)_+,\qquad
 (Hq)(t)=\sum_{\alpha=(i,j)} q_\alpha\lambda_j(t) e_i .
$$
这里 $e_i$ 是场实坐标基。定义残余路径 $r(t)=X_t-(Hx)(t)$。平移 $X\mapsto X+Hq$ 恰使 $x\mapsto x+q$，且 $r$ 不变。$r$ 包含所有未选中模的连续路径、所选模在各自短窗外的路径及未平移的全部采样坐标。在选中的短窗内，它包含去掉指定三角脉冲分量后的轨迹。

允许再给定原始观测向量 $Y=L X_{\rm frames}+\eta$，其中 $\eta\sim N(0,\Sigma)$，$\Sigma$ 正定，$L$ 是任一原相机的实线性读出。将对应平移的读出变化记为 $Aq=L(Hq)_{\rm frames}$，令
$$
 \Lambda=R^2+\|\Sigma^{-1/2}A\|_{\rm op}^2 .
$$
没有给定带噪电影时令 $A=0$。如果需要包括符号和正倒标签，按实际驱动及播放顺序分别定义 $L$ 和路径。只要取各标签上的最大 $\Lambda$，以下结论同样适用于先给定再遗忘标签。$x$ 的物理时刻定义须在各臂一致，或跟随播放顺序同步变换。

令 $y$ 为 $(r,Y)$ 或其任意可测函数。则除概率 $C e^{-cR^3}$ 的 $y$ 外，有
$$
 \boxed{\begin{aligned}
 D_{\rm KL}(\rho(\cdot|y)\Vert\rho(\cdot+q|y))&\le C\Lambda |q|^2
     &&(|q|\le\sqrt R),\\
 \int|\nabla\sqrt{\rho(x|y)}|^2dx &\le C\Lambda,\\
 \Pr(|l(y)\cdot x-d(y)|\le t\mid y)&\le C\sqrt{\Lambda}\,t
     &&(|l|=1),\\
 \operatorname{Cov}(x\mid y)&\succeq c\Lambda^{-1} I .
 \end{aligned}}\tag{S9}
$$
原仪器增益还原后的每实坐标噪声方差若 $\gtrsim R^{-2}$，则 $\Lambda\asymp R^2$。若相对噪声有固定正下端，单腿功率 $P_i\gtrsim R^{-2}$ 已足够。对更小噪声保留 $\Lambda$。该定理不允许在 $y$ 中加入目标坐标本身的无噪读数。

### 证明

将第 2 节的 $h$ 换成 $Hq$，时间积分改为整段。每个脉冲只在长度 $2\tau$ 的窗中出现，导数几乎处处有界于 $1/\tau$。$R\ge4$ 时 $\tau\asymp_h R^{-2}$。因此 (S6) 仍成立，只需把 $\mathcal E$ 换成窗口并上的时间平均，常数允许依赖固定 $h,m$。给定真实读数时再将路径密度乘以
$$
 Z_q^{\rm det}=\exp\left\{\langle \Sigma^{-1}\eta,Aq\rangle
 -\tfrac12\|\Sigma^{-1/2}Aq\|^2\right\}.
$$
在乘积倾斜下，$X+Hq$ 与 $\eta-Aq$ 具有原独立联合律，$y$ 完全不变。因而对有界测试 $f$，
$$
 E[Z_q Z_q^{\rm det} f(x,y)]=E[f(x-q,y)].\tag{S10}
$$
无读数时删去仪器项。

说明条件密度的存在。对每个固定平移 $q$，(S10) 的密度严格正，故 $(x,y)$ 的联合律与 $(x-q,y)$ 的联合律等价。令 $q$ 按独立非退化高斯平均，所得联合律仍与原联合律等价。平均后的 $x$ 给定 $y$ 有处处正的密度。由测度分解，原 $x$ 给定 $y$ 也具有几乎处处正的 Lebesgue 密度。此步不要求残余路径有有限维密度。

对 (S10) 作条件 Jensen，得
$$
 \log\!\frac{\rho(x+q|y)}{\rho(x|y)}
 \ge L_1(x,y)\cdot q-V_1(x,y)|q|^2,\qquad
 E(V_1-C_1\Lambda)_+\le C e^{-cR^3},
 \tag{S11}
$$
其中 $L_1$ 是总对数权的一次系数给定 $(x,y)$ 的条件均值，$V_1=E[U|x,y]+\|\Sigma^{-1/2}A\|^2/2$。先对所有有理 $q$ 同时使用该式。对给定 $y$ 按 $x$ 积分，左侧不大于零。令 $q$ 沿正负有理方向趋于零，得到 $E[L_1|y]=0$。因此 KL 上界只含 $E[V_1|y]|q|^2$。除指数小例外，$E[V_1|y]\le C\Lambda$。平移在一范下连续，KL 下半连续，故对所有实 $q$ 也成立。

由 $\int(\sqrt p-\sqrt q)^2\le D_{\rm KL}(p\Vert q)$，条件密度平方根沿各坐标的二范差商一致有界。差商弱收敛子列与紧支测试配对得到弱导数及 (S9) 第二式。故条件密度本身的弱梯度一范至多 $C\sqrt\Lambda$。对任一方向取一维边际，密度上确界不超过这个数。取 $t=c/\sqrt\Lambda$ 使小区间概率至多 $1/2$，便得到协方差下界。这一证明不对条件路径密度作经典微分。

同理，(S11) 对 $q$ 作 Fubini 后，在 $|q|\le\Lambda^{-1/2}$ 且 $q\cdot L_1\ge0$ 的半球积分。以 $\{V_1\le 2 C_1\Lambda\}$ 替换 $G$，(S3)、(S8) 仍成立，其中 $R$ 分别换为 $\sqrt\Lambda$。

### 对遗漏和腿的直接推论

令 $x$ 为和腿 $d=b+c$ 的某一帧两实坐标，条件为其余全部模的路径和原 B 读数。此时 $A=0$。$I_d$ 给定条件是该腿的实线性型，系数范数平方为 $S_b S_c/2$，于是
$$
 \operatorname{Var}(I_d|y)\ge cR^{-2}S_b S_c
$$
除概率 $C e^{-cR^3}$ 的条件配置外成立。甚至可在条件中保留和腿自身去掉这个脉冲后的轨迹。反过来，给定 $b,c$ 的全时刻连续路径与 $d$ 的路径，换成目标腿 $e$ 并保留 B 读数，右侧改为 $c S_b S_c/\Lambda$。这是低模条件方差的下端，只能防止把未测相位当成确定函数，并未给出其与时间奇预测的条件协方差下界。
