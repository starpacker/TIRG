# D-B04 第二轮　固定主动稳态下的真实条件协方差全轨道正号

**物理结论。** 在原固定主动驱动及薄壳适用域内，三组固定锐掩码的高对中心协方差在所有同轨道非对角相加后仍严格为正，其中两组来自 A 相机实际的 $c_A\pm a$ 荷。这个结论排除了在这些**旋转平均的中心项内部**靠主动修正完全抹去表面效应。它没有判定相机单行、非中心化项或电影方向 KL 的净效应。D-B04 仍为 PARTIAL。

## 一　目标与新界

沿用第一轮 REPORT_ZH.md §1 的原连续实 M1、无外场、实 Fourier 共轭、固定任一驱动号、物理时间 $s=R^2t_{\rm eng}$、$\psi=X/\sqrt R$、$V=R^3$。$\Pi$ 投到原球 $B_R$，$D=\nabla/R$，$K=-9D^2$ 表示负九倍缩放 Laplacian。归一 Haar 测度下

$$
 d\psi=b(\psi)\,ds+\sqrt{2/V}\,dW_s,\qquad
 b(\psi)=-(K+\tau)\psi-\Pi\psi^3/18+9\tilde g\Pi|D\psi|^2,
 \quad \tilde g^2=.0012,\quad -1\le\tau\le C,\quad \alpha=9+\tau .
$$

时间 0 是任意平稳时刻。$P$ 是 $R-12\le |x|\le R$ 全外壳的正交投影，实维 $n=O(R^2)$。采用上游真实场径向势尾、薄壳收缩 $\operatorname{sym}P b'(\psi)P\preceq-\kappa I$ 和因果中心矩，要求 $\kappa>0$ 一致。与 D-B02 §1 一致，条件信息 $\mathcal A$ 至少含截至 0 的完整 $(I-P)\psi$ 历史，可另加低未来、原相机读数及独立读出随机数。只许添加低路径和独立随机数的函数。混合两号时将号也放入 $\mathcal A$。写 $\pi=E[\cdot\mid\mathcal A]$，

$$
 C^\pi=\operatorname{Cov}(PX\mid\mathcal A),\qquad
 U=R^2 C^\pi=V\operatorname{Cov}(P\psi\mid\mathcal A).
$$

这是分析条件化，不能将 $C^\pi$ 等同于仅给原电影的后验。$W$ 是任意 $0\le W\le1$ 的 $\mathcal A$ 可测权，可取真实电影的有界标记平方。$W_s$ 表示布朗运动，与标量权 $W$ 区分。相机、$h=.004$ 与观测预算均未改。

取 $a=(1,0,0),\,b_0=(1,1,0),\,c_A=(1,2,0),\,e=(0,1,0)$。记 $q=j+k$ 的带符号置换轨道为 $\mathcal O$，$m=|\mathcal O|$。对 $r\in\mathcal O$，$\operatorname{av}_r$ 平均全部送 $q$ 到 $r$ 的 $48/m$ 个变换所送出的 $(j',k')$。令

$$
 \mathcal O_z=\{r:z+r\in\mathrm{ran}_{\rm freq}(P)\},\quad
 D_r(z)=\operatorname{av}_r
 (1_{z+j'\in B_R}-1_{z+k'\in B_R}),\quad
 M_z=(D{\bf1}^t+{\bf1}D^t)/2
$$

其中 $D$ 在 $M_z$ 中表示列 $(D_r(z))_{r\in\mathcal O_z}$。在 $x=z+r$ 行这就是原差 $1_{x-j'\notin B_R}-1_{x-k'\notin B_R}$。沿用第一轮的二驱动表面协方差归一化，

$$
 P_W=\frac1m\sum_r E[W|X_r|^2],\qquad
 T_W(C^\pi)=\frac1m\Re\sum_z\sum_{r,l\in\mathcal O_z}
 D_r(z)E[W\bar X_r X_l C^\pi_{z+r,z+l}].
$$

散射总转移 $r-l$ 固定，协方差内部所有中间转移均保留。$D\ne0$ 的行必有 $|x|\ge R-\max(|j|,|k|)$，其他列至多再向内 $2|q|$，下表三组都小于 12。因此只要该行有贡献，列只需检查原球掩码。若 $P_W\ge R^{-M}$ 对某固定 $M$ 成立，得到

$$
 \boxed{\quad\liminf_R\frac{\alpha T_W(C^\pi)}{\pi_{\rm circ}P_W}\ \ge\ \Gamma_{jk}\quad},\qquad \pi_{\rm circ}=3.14159\ldots .
 \tag{1}
$$

| $j,k$ | $q$ | $m$ | $\Gamma_{jk}$ 向下取整 |
|---|---|---:|---:|
| $2b_0,b_0$ | $3b_0$ | 12 | .15678 |
| $c_A,a$ | $2b_0$ | 12 | .07815 |
| $c_A,-a$ | $2e$ | 6 | .01077 |

全轨道是**显式**取和，任意相关低权无需旋转不变。单相机一行不能凭此表给下端。$3b_0$ 是内部荷，未增加任何相机模。

## 二　真实后验上的壳迹上端

以下使用若干待检半正定矩阵 $M=M(\zeta)$，$\zeta$ 为有界定维复向量。它们由确定性有界算子范矩阵及有界系数有限线性组合而成。各固定阶矩下，若某误差为 $O_p(R^{2-\delta})$，$\delta>0$，此处 $O_p$ 表示概率 $L^p$ 范上界，则对 $w=W\sum_{r\in\mathcal O}|X_r|^2\le R\|\psi\|^2$ 有

$$
 E[w|\mathrm{err}|]=o(R^2 Ew).
 \tag{2}
$$

这是带权 Hölder，$Ew=mP_W$，取 $p$ 充分大即可。先逐个确定性矩阵估计，再取有限项上端，因而允许 $\zeta$ 与全路径相关。对后验不等式要求 $M,w$ 为 $\mathcal A$ 可测。

调用同批 D-B02 第一轮 REPORT_ZH.md §§2–3 的短窗删噪耦合。具体取 $T=\log R/[2(C_0+\kappa)]$，$C_0$ 为全场单边界常数。$Y$ 从 $-T$ 真实初值出发，只删去该窗壳噪声，保留低噪声和原漂移。给定 $Y$，从零出发的 $dZ_s=A_s Z_s\,ds+\sqrt{2/V}P dW_s$ 是高斯，$A_s=P b'(Y_s)P$。这里 $Y$ 独立于窗内壳噪声，$Z$ 没有给定真实历史。由该耦合式 (4)–(6)，有低历史可测预测 $\widehat H$，且对每个固定 $p$

$$
 \big[\|P\psi_0-\widehat H-Z_0\|\big]_p\lesssim R^{-(1+\delta_0)/2+o(1)},
 \qquad\big[\sup\|Y_s\|\big]_p\lesssim1,\qquad \delta_0=\kappa/(C_0+\kappa)>0 .
$$

记 $G_s=V\operatorname{Cov}(Z_s\mid Y)\preceq\kappa^{-1}I$。新用到的壳上平均耗散比 $\kappa$ 强。以 $M_f$ 表乘法，对实函数分部积分再复化得

$$
 \operatorname{sym}A_s=-\alpha I-P M_{Y_s^2}P/6+E_s,\qquad
 E_s=P(9-K)P+\tilde g P M_{K Y_s}P .
$$

厚度固定的两壳交格点数 $N(p)\lesssim R^2/(1+|p|)$。将格点增厚为单位立方，取到两球心距离 $\rho,s$ 为变量，体元为 $2\pi_{\rm circ}\rho s\,d\rho\,ds/|p|$，零移位单算。故

$$
 \|P M_{K Y}P\|_{\rm HS}^2=\sum_p N(p)(9|p|^2/R^2)^2|Y_p|^2\lesssim R\|Y\|^2.
$$

令 $A^0=A-E$，保持全部反对称部分。$A^0$ 演化算子范至多 $e^{-\alpha(s-u)}$，其 Lyapunov 解 $G^0_0\preceq I/\alpha$。两方程相减，源为 $E_sG_s+G_sE_s$，迹范至多 $2\sqrt n\|E_s\|_{\rm HS}/\kappa$。由时间卷积，$[\|G_0-G^0_0\|_*]_p\lesssim R^{3/2}$。给定 $Y$，对每个确定性有界矩阵，$V Z_0^*M Z_0-\operatorname{tr}(MG_0)$ 的 $p$ 阶范至多 $C_p\sqrt n$，由独立标准高斯平方中心化展开即得。复坐标按实正交基复化处理。先展开确定性矩阵再合成 $M(\zeta)$。预测误差平方代换 $Z_0$ 时由 Cauchy 至多支付 $O_p(R^{2-\delta_0/2+o(1)})$。条件均值的二次误差最小，故

$$
 E[w\,\operatorname{tr}(MU)]\le \alpha^{-1} E[w\,\operatorname{tr}M]+o(R^2 Ew).
 \tag{3}
$$


## 三　壳得分需要的局部估计

要让下一节的布朗得分平方在 $R^2$ 量级内集中，需要控制漂移导数最坏壳方向。这里给出一个局部引理。它只用投影三次力，不假设全空间六阶矩。

**引理。** 在 $\|\psi\|_4+\|\Pi\psi^3\|_2\le C$ 上存在绝对 $\epsilon>0$，使 $\|\psi\|_\infty\le C'R^{3/4-\epsilon}$。上游 force.md §1 与径向尾已使前提在任意固定多项式时窗以任意多项式高概率成立，常数可依所需尾阶选取。

证明。以任意 $x_0$ 为中心，在 $\mathbb R^3$ 上写周期延拓
$u(y)=R^{-3/4}\psi(x_0+y/R)$。频率在闭单位球，周期 $2\pi_{\rm circ}R$，每基本胞上未归一积分给 $\|u\|_4\lesssim1$ 和 $\|\Pi_1 u^3\|_2\lesssim R^{-3/4}$。取 $k_d(y)=(1+|y|/d)^{-10}$，$F(d)=\int_{\mathbb R^3} k_d |u|^4$，$2\le d\le R$。分胞求和给 $F(d)\lesssim1$。光滑扩频卷积核在单位球上等于恒等，由 $k_d(y)/k_d(x)\le(1+|x-y|)^{10}$ 及加权 Young 得 $\int k_d|\nabla u|^4\lesssim F(d)$。

取非负 Schwartz 函数 $\theta$，在 $|y|\le1$ 上有正下界且 Fourier 支撑在半径 $1/2$ 球内，可取窄频核的模平方。设 $a_d=1-1/d$。$u(a_d y)\theta(y/d)$ 的欧氏频率严格在单位球内。展开周期三次多项式并积分，故

$$
 \int u^3 u(a_d y)\theta(y/d)\,dy
 =\int (\Pi_1 u^3) u(a_d y)\theta(y/d)\,dy
 =O((d/R)^{3/4}).
$$

最后一步用带权 Cauchy，$\int k_d|\Pi_1u^3|^2\lesssim R^{-3/2}$，$\int k_d|u(a_d y)|^2\lesssim d^{3/2}$。这个测试允许使用非周期窗，积分在整个欧氏空间。

要将测试第二因子还原为 $u(y)$，在 $|y|\le c d$，$0<c<1$，用沿线积分梯度、Hölder、$a_d\ge1/2$ 及上述加权梯度界，误差 $\le C c F(d)$。其余区域误差由 Young 及换元至多
$C\int_{|y|>cd/2}k_d|u|^4\le C_c[F(2d)-F(d)]$，
因为该区 $k_{2d}/k_d$ 一致大于 1。$\int u^4\theta(y/d)$ 也从下控制 $F(d)$ 的内区，外区同样付差分。选定小 $c$ 吸收第一误差，得到

$$
 F(d)\le C(d/R)^{3/4}+C_c[F(2d)-F(d)] .
$$

移项后 $F(2d)$ 系数严格小于 1，迭代至 $d\asymp R$ 得 $F(2)\lesssim R^{-4\epsilon}$，对某固定 $\epsilon>0$ 成立。光滑扩频卷积在原点给 $|u(0)|^4\lesssim F(2)$。$x_0$ 任意，证毕。

由同批 D-B01 第一轮式 (2)，壳函数 $\|v\|_4+\|Dv\|_4\lesssim R^{1/4}\|v\|_2$。该式也可把频率按最大坐标及其符号分六片，对片内平方卷积用上节两壳交计数，因和频率 $\gtrsim R$，每和的分解数 $O(R)$。故

$$
 \|\psi^2 v\|_2\le\|\psi\|_\infty\|\psi\|_4\|v\|_4
 \lesssim R^{1-\epsilon}\|v\|_2,\qquad
 \|D\psi\cdot Dv\|_2\lesssim R^{1/4}\|v\|_2 .
$$

第二式用光滑扩频的 $\|D\psi\|_4\lesssim\|\psi\|_4$。得到 $\|b'(\psi)P\|_{\rm op}\lesssim R^{1-\epsilon}$，另逐个 Fourier 模直接估计得 $\|b'(\psi)P\|_{\rm HS}\lesssim R$。

## 四　条件得分与随机低权

令 $\lambda=2\alpha$，$T_1=\log R$，$\chi(s)=(e^{-\lambda|s|}-e^{-\lambda T_1})_+/(1-e^{-\lambda T_1})$。在 $[-T_1,T_1]$ 窗给每个确定壳方向 $v$ 取适应性布朗控制 $\sqrt{V/2}\,B_s v$，其中

$$
 B_s=\chi' P-\chi b'(\psi_s)P,\qquad
 S=2^{-1/2}\int B_s^*\,dW_s .
$$

确定切线为 $\chi v$，在整个低路径上恒为零，窗末归零，未来也不变。真实布朗分部积分给

$$
 \pi S=0,\qquad \pi[\sqrt V(P\psi_0-\pi P\psi_0)S^*]=I .
$$

具体地，对光滑有限时低坐标及读出噪声函数 $f$，$\partial_{\rm control} f=0$，乘上 $\psi_0$ 求导只余 $f v$。适应控制的对偶积分是 Itô 积分。有限维漂移的单边界给切线传播范 $\le e^{C_0\Delta s}$，径向矩给控制平方可积，可先局部化再用这些矩去截断。独立读出和窗前历史先条件化，低柱函数稠密再取极限，实基恒等式复化即得上式。

因此对低可测 $M\succeq0$，

$$
  (\!E[w\,\operatorname{tr}M]\!)^2
 \le E[w\,\operatorname{tr}(MU)]\ E[w S^* M S].
 \tag{4}
$$

为防止用无权 Fisher 代替相关低权下的成本，先对每个确定性有界矩阵单独在路径上展开 Itô 平方，再组合。结果为

$$
 E[w S^*M S]=\tfrac12 E\left[w\int\operatorname{tr}(MB_s^*B_s)\,ds\right]+o(R^2 Ew).
 \tag{5}
$$

证明是沿时构造 $S_t$。上一节的好界从首次失败时停止，停止前 $B_s$ 算子范 $\lesssim R^{1-\epsilon}$、HS 范 $\lesssim R$，故向量 BDG 给 $[\sup_t\|S_{t\wedge\tau_*}\|]_p\lesssim_p R\sqrt{\log R}$。Itô 余鞅由 $B_s M S_s$ 的二范控制，再用 BDG 支付 $O_p(R^{2-\epsilon}\log R)$。坏事件用任意多项式尾及粗多项式矩去掉，后者直接由有限带限、径向矩和 BDG 得到。合成有限维参数矩阵再用 (2)。这里未把路径相关的 $M$ 或 $w$ 放进适应性积分。

## 五　正迹成本与低动量结构

按每个 $z$ 的有序重排后相同的 $D$ 多重集分组，以下简称一类。$t={\bf1}^tD,\ d=D^tD,\ n_z=|\mathcal O_z|$，$D=0$ 省略。$M_z$ 的正、负部各至多秩一，迹分别为

$$
 \ell_\pm=(\sqrt{n_z d}\pm t)/2 .
$$

有正部时其单位特征向量 $v_z$ 正比于 $D+\sqrt{d/n_z}{\bf1}$。令 $\rho=\|v_z\|_1^2$，同类相同。写 $\zeta_l=X_l/(\sum_r|X_r|^2)^{1/2}$，零分母处任取单位向量。将 $u_z=\operatorname{diag}(\zeta_l)v_z$ 嵌入 $x=z+l$ 的壳坐标。对这一类取 $M=\sum_z\ell_+ u_z u_z^*$。显然这是定维系数矩阵和，每个壳坐标至多覆盖 $m$ 次，故确定性系数矩阵的算子范一致有界。由类内立方协变性，逐个低向量都有

$$
 \operatorname{tr}M=\ell_+\#\{z\}/m,\qquad
 \sum_z\ell_+\|u_z\|_1^2\le\rho\,\operatorname{tr}M .
 \tag{6}
$$

第一式因为各 $l$ 上 $|v_{z,l}|^2$ 总和相同。第二式逐块用 $(\sum_l|\zeta_l| |v_{z,l}|)^2\le\sqrt\rho\sum_l|\zeta_l|^2 |v_{z,l}|$，再利用各 $l$ 上 $|v_{z,l}|$ 总和相同。负部也按同样方式组成 $M^-$，其总迹以 $\ell_-$ 替换。对 $U$ 的正负迹差之和乘 $w/(m R^2)$ 再取期望，恰为定义的 $T_W(C^\pi)$。

下设 $Z=\|\psi\|_2^2,\ Q=\|\psi\|_4^4,\ y=\|D\psi\|_2$，与第二节的辅助高斯过程分开记。每个 $u=u_z$ 只含固定直径频率簇，记

$$
 F_s u=\Pi(\psi_s^2u)/6-18\tilde g\Pi D\psi_s\cdot Du .
$$

用 $\|u\|_\infty,\|Du\|_\infty\le\|u\|_1$，此处右边为 Fourier 系数一范。关键在于有号交叉项的主动部分满足

$$
 -18\tilde g\,\Re\langle u,D\psi_s\cdot Du\rangle
 =-\tilde g\int K\psi_s\,|u|^2
 =O(R^{-2}\sqrt Z\,\|u\|_1^2),
$$

因为所有差频固定。因此
$-O(R^{-2}\sqrt Z)\|u\|_1^2\le\Re\langle u,F_su\rangle\le(Z/6+O(R^{-2}\sqrt Z))\|u\|_1^2$。平方余项即使允许全部高差频散射也有

$$
 \|F_su\|^2\le C_F H_s\|u\|_1^2,\qquad
 H_s=.053Q+6.6y^2,\quad C_F=\frac1{36(.053)}+\frac{324\tilde g^2}{6.6}.
$$

这里使用完整球投影收缩和带权 Cauchy。$B_su=(\chi'+\alpha\chi)u+\chi F_su+O(R^{-1}\chi\|u\|)$，球壳动能代换总误差为 $o(R^2 Ew)$，由径向矩和 (2) 可见。

需要控制 $H_s$ 的时间预算。按第一轮 §2 分部积分，

$$
 \tfrac12 L Z\le 4.19+Z-9y^2-Q/18+9|\tilde g|\sqrt Q\,y/2
 \le4.19+Z-H_s .
$$

在整个窗上 $Z\le21.8$ 以任意多项式高概率成立。第一轮指数 Lyapunov 给单时 $Z>21.75+\eta$ 的指数尾，固定小 $\eta>0$。对窗分固定细网格，在每段首次达到 $21.8$ 前漂移上端 $\le2(4.19+21.8)$，鞅括号密度 $\le8(21.8)/V$，指数鞅并界即可。于是

$$
 \int\chi^2 H_s\,ds\le (4.19+21.8)/\lambda+21.8/2+o(1).
$$

具体地，$-\tfrac12\int\chi^2\,dZ=\tfrac12\int(\chi^2)'Z$ 只在过去半窗付正变差，至多 $21.8/2$。余鞅任意固定 $L^p$ 范为 $O_p(V^{-1/2})$，按 (2) 吸收，以上 $o(1)$ 按此带权意义使用。

自由平方代价 $\tfrac12\int(\chi'+\alpha\chi)^2=5\alpha/4+o(1)$。交叉代价只须计过去半窗，因为未来 $\chi'+\alpha\chi\le0$，而 $\int_{s<0}\chi(\chi'+\alpha\chi)=3/4+o(1)$。合并 (5)–(6)，得

$$
 E[w S^* M S]\le\alpha K(\rho)(Ew)\operatorname{tr}M+o(R^2 Ew),\qquad
 K(\rho)=5/4+.8\rho .
$$

每单位 $\rho$ 的额外代价除以 $\alpha$ 后至多

$$
 \frac{3(21.8)}{4\cdot6\cdot 8}
 +\frac{C_F}{16}\left(\frac{25.99}{16}+10.9\right)
 =\frac{13381883093}{16790400000}<.8.
$$

由 (4) 得正部的下端 $(Ew)\operatorname{tr}M/[\alpha K(\rho)]-o(R^2 Ew)$。这里即使某类总迹为 $o(R^2)$ 也可用 $x^2/(a x+b)\ge x/a-b/a^2$。负部用 (3) 的上端。最终

$$
 \liminf_R\frac{\alpha T_W(C^\pi)}{\pi_{\rm circ} P_W}
 \ge \liminf_R\frac{1}{\pi_{\rm circ} m R^2}
 \sum_z \bigg[\frac{\ell_+}{5/4+.8\rho}-\ell_-\bigg].
 \tag{7}
$$

$\ell_+=0$ 时第一项取零。这里的正号完全在实际主动后验上求得，未使用被动 Hessian 近似、可逆性或小驱动展开。

## 六　整数角积分复算

几何极限沿用协作 Agent3 的 orbit.md §5 格线论证。对有限平移集合 $\{r,j',k'\}$，将 $1_{z+v\in B_R}$ 替为 $1_{\omega\cdot v\le t}$，$\omega\in S^2$。严格排序的相邻平移 $v,w$ 之间，格点数除以 $R^2$ 的弱极限为 $(\omega\cdot(w-v))_+d\Omega$。沿 $w-v$ 的本原格线计数，非切向端每线损失平移的整数倍数，投影余面积恰抵消本原长度；切向带和有限个并列邻域逐次缩至零即可。这样 (7) 右侧有极限，按排序前缀逐层相加。不对厚度固定的锐壳假设独立的均匀角分布。

同目录执行

~~~sh
python verify2.py
~~~

只用标准库。以 $\omega_1\ge\omega_2\ge\omega_3\ge0$ 的球面三角形为初域，所有平移差零平面逐个整数射线切割，累加后乘 48。每条边 $p\to q$ 的向量面积为 $(p\times q)\arctan(\sqrt c/d)/(2\sqrt c)$，$c=|p\times q|^2,d=p\cdot q>0$。按协作证书用 $H=c+d^2$，将标量因子（不含 $1/2$）从 $d/H$ 开始按 $2k c/((2k+1)H)$ 递推。逐次向下取整至 $10^{-24}$，逐边检查 $c/H\le2/3$，累计误差上端为每步三个末位单位。$\pi_{\rm circ}$ 用 Machin 公式交错和夹逼。正特征向量的 $\rho$ 用

$$
 \rho=\frac{(\sum_i|D_i+\sqrt{d/n_z}|)^2}{2d+2t\sqrt{d/n_z}}
$$

作有理上包，分母非正的零正部另算。脚本用未除稳定子重数的整数 $D$，只在特征值除回该重数。验证积分总迹与 $|j|-|k|$ 相容。日志中小数供阅读，最终断言使用有理数。三个角域分别切成 187、311、160 片，(7) 的正项下端和负项绝对值上端分别为

| 荷 | 正部下端 | 负部上端 | 差的下端 |
|---|---:|---:|---:|
| $3b_0$ | .425044 | .268262 | .156783 |
| $2b_0$ | .367612 | .289456 | .078157 |
| $2e$ | .623813 | .613037 | .010777 |

差先用精确值相减再向下取整。核范归一上界复得 1.950737、1.814980、2.462141。脚本验证有限几何与代价常数，未对动力学定理作形式化证明。

## 七　回到原固定 mask 与物理系数

把第一轮 §1 的实际系数也放回**整个固定外壳**。令

$$
 f_{x,j'}=\frac{-2K_x^{\rm eng}+36x\cdot j'}
 {2K_x^{\rm eng}+3m_R-18x\cdot j'+2K_{j'}^{\rm eng}},\qquad
 K_x^{\rm eng}=9|x|^2,\qquad m_{\rm abs,R}=\frac{18}{18+3m_R/R^2}.
$$

对所有 $z+r,z+l\in\mathrm{ran}_{\rm freq}(P)$，用

$$
 \operatorname{av}_r(1_{x-j'\in B_R}f_{x,j'}-1_{x-k'\in B_R}f_{x,k'})
$$

代替 $D_r$，记所得和为 $T_W^{\rm full,P}$。$m_R\ge0,\ m_R/R^2=O(1)$ 时逐项为 $m_{\rm abs,R}D_r+O(R^{-1})$，包括两个原掩码均在球内的项。由 $|U_{xy}|\le(U_{xx}+U_{yy})/2$、各壳坐标至多常数次重叠、(3) 取 $M=I$，得

$$
 T_W^{\rm full,P}=m_{\rm abs,R}T_W(C^\pi)+O(P_W/R).
$$

这一步只处理固定外壳内的非恒定乘子，不能乘上 $R$ 延拓到整条宽带。两位置、二驱动、工程 $u_R=R/3,\ g_R^2=.0012/R$ 的这一候选贡献是

$$
 2u_Rg_R^2 T_W^{\rm full,P}
 =\frac{m_{\rm abs,R}}{1250}T_W(C^\pi)+O(P_W/R)
 \ \ge\ \frac{\pi_{\rm circ}m_{\rm abs,R}}{1250\alpha}
 (\Gamma_{jk}-o(1))P_W .
$$

上端由 (3) 或正半定迹控制为 $O(P_W)$。因此本项相对 $p_BJ_B$ 的量级恰为 $P_W/(p_BJ_B)$。若 $E W\lesssim J_B^2$，由径向尾仅得 $P_W\lesssim R J_B^2$（有有限幂质量下端时），不足以判定该比值。没有把 $R$ 当作独立物理 $\xi$。

**仍欠的项。** 对这三条轨道，(1) 直接估计了真实条件协方差，自动包含该对象内的宽动量反馈，既没有截成两步，也没有假设主动协方差等于被动逆。这不单独控制另一个相对掩码下的宽带 dressed inverse。原未中心化高对还有 $m_x\bar m_y$，不同轨道和补带也可同阶。低权若为有符号方向导数，正负分解只给两项各自的界，不能相减下界。协作者 mixed routing 提醒 $x\leftrightarrow y$ 交换 $c_A,c_B$ 时同时交换 $a,e$，所以本表平均不能推出两台相机单行的差。尤其 $c_A+a=2b_0$ 与 $c_B+a=(3,1,0)$ 属于不同轨道。没有对原五帧 KL、有限盒初态和时间步误差形成新夹逼，不触及确认集，不满足重开条件。

**依赖与可复算范围。** 采用第一轮同基准源，新增同批 D-B01 式 (2)、D-B02 §§1–3、协作 force.md §1 的投影力定理，借鉴 Agent3 orbit.md §5 的几何证书。上游定理均仅用于原径向矩、质量窗与薄壳收缩的适用域。未验证原临界调谐对所有 $R$ 满足这些输入。证明为连续稳态、固定驱动下条件解析结果，未购入物理样本，未复用任何确认读数。
