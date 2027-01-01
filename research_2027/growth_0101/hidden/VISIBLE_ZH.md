# 只看剩余场的固定读数、投影预解算子与方向增量

原三维 M1，零外场，固定 $a=.18\sqrt3$，单位球 $P$，
$0\le\beta\le.234$，包括 $.15625,.234$。
取固定整数频标的共轭闭合块 $B$，例如单零模或零模加完整第一壳，
$n=|B|$ 为实维数。写 $L$ 为块投影，$H=P-L$，$x=LX,Y=HX$。
遵循[原始方向增量](../../collective_0101/analysis/RAW_ZH.md)记号，
$H_B=V E\|x-E[x\mid Y]\|^2$，
$\Delta_B$ 为给出起始长波块后增加的方向 KL 率。
这里给出只用真实 $Y$ 观测的上下界。下文的 $H$ 是投影，不是 $H_B$。

## 1. 两种固定读数

取[斑块构造式 (4)](../analysis/PATCH_ZH.md)的同一个有界光滑
$n$ 维函数 $g(Y)$。参数一次固定，不依赖待测快照或体积。
在以下两个读数中任选其一，
$$
 Z=g(Y_h)\quad\text{或}\quad
 Z=\int_0^\infty \alpha e^{-\alpha t}g(Y_t)\,dt .                      \tag{1}
$$
第一种用充分小且固定的 $h>0$，第二种用充分大且固定的 $\alpha>0$。
定义 $\mathcal D_Z=V E\|Z-E[Z\mid Y_0]\|^2$。
则大盒上有
$$
 \boxed{\quad c\mathcal D_Z-C\le\Delta_B\le C\mathcal D_Z+C,
       \qquad c H_B-C\le\mathcal D_Z\le C H_B+C.\quad}              \tag{2}
$$
常数可依赖选取的读数。单零模情形只需第二帧的一个有界标量，
七维块只需第二帧的七个有界标量。第一帧仍读完整 $Y_0$。
读数在观测前已固定，不按第一帧选方向。整个方向增量即使发散，
也可用这些剩余场的数值控制到常数倍。

设 $\mathsf C$ 是稳态条件投影 $E[\cdot\mid Y]$，$\mathcal L$ 是原场生成元，
$U_\alpha=\mathsf C\alpha(\alpha-\mathcal L)^{-1}\mathsf C$。
记 $K_h=\mathsf C P_h\mathsf C$，其中 $P_h$ 是真实转移半群。
两种读数分别有精确等式
$$
 \begin{aligned}
 \mathcal D_h&=V(\|g\|_2^2-\|K_hg\|_2^2),\\
 \mathcal D_\alpha
 &=V(\langle g,U_\alpha g\rangle-\|U_\alpha g\|_2^2)
  =\tfrac V4(\|g\|_2^2-\|(2U_\alpha-I)g\|_2^2).
 \end{aligned}                                                     \tag{3}
$$
这里均为真实稳态二范数，$g$ 可先减去均值。
第一式是全方差。第二式对 (1) 的两重时间积分按先后次序分区，
用平稳性得到 $E\|Z\|^2=\langle g,U_\alpha g\rangle$，
且 $E[Z\mid Y_0]=U_\alpha g$。不需把 $Y_t$ 当成 Markov 过程。
特别地只用观测到的正向投影预解算子，即有
$$
 \Delta_B\ge cV(\|g\|_2^2-\|(2U_\alpha-I)g\|_2^2)-C.             \tag{4}
$$

## 2. 两份候选低块的真实前向响应

记 $\bar Z(X)=E[Z\mid X_0=X]$。下面证明在只由 $Y$ 判定的好集合上，
对固定大球中所有 $x,x'$ 同时成立
$$
 \langle x-x',\bar Z(Y+x)-\bar Z(Y+x')\rangle
    \ge c_0\|x-x'\|^2 .                                             \tag{5}
$$
同时 $\bar Z$ 全局 Lipschitz，$E\|Z-\bar Z(X_0)\|^2\le C/V$。
先选固定充分大球使 $x$ 超球二矩指数小。
取好集合为 $\int Y^4\le C_0$ 及 [PATCH_ZH.md 式 (3)](../analysis/PATCH_ZH.md)
的斑块事件。由势能尾和该文的热浴平移，该集合的补集概率至多
$Ce^{-c V}$。$C_0$ 取固定充分大常数。

第一步是确定的漂移配对。对同一 $Y$ 及上述任意两候选块，
设 $u=x-x'$，$B_0=Y+x'$，$W=H[b(Y+x)-b(Y+x')]$，则
$$
           \langle u,\partial_Y g(Y)[W]\rangle\ge c_*\|u\|^2.      \tag{6}
$$
核对[原斑块正号证明](../analysis/PATCH_ZH.md)中常场起点的替换。
写 $Z_0=-TY$，$T$ 为该文的非负空间卷积。
$TB_0=-Z_0+Tx'$ 且 $\|Tx'\|_\infty\le C$，
故在 $Z_0\ge M$ 上，
$$
 \tfrac16 T B_0^2+\tfrac16 u(r)T B_0+u(r)^2/18\ge Z_0^2/12
$$
对大 $M$ 一致成立。
每个 $x'$ 物理梯度的上确界至多 $C/R$，
故主动项的新增梯度交叉至多 $C\|u\|/R^2$。
扣除低投影的上确界、卷积内替换 $u$ 的一范数代价、格中心替换代价
仍分别为 $C\|u\|,C\|u\|/R,C_M h_{\rm cell}\|u\|^2$
（最后一项按与 $u$ 配对后的误差计）。
其余按该文第 3 节同一次序选择格和阈值即得 (6)。
这些选择对整个候选球同时有效。

第二步把 (6) 传给固定正时间。
令 $z=Y+x_*$ 为线段上的任意起点，$e\in E_B$ 为实单位向量。
对原真流用 $J_{s,t}$ 表示一阶传播，$J_t=Db(X_t)$。
则
$$
     \partial_e P_t g(z)
       = t\,\partial_Y g(Y)[H Db(z)e]+O(t^{3/2}),\qquad 0<t\le1 .     \tag{7}
$$
误差对大盒、好集合和线段一致。为证明它，注意 $g$ 对场坐标有全局
有界的一阶导数和二阶导数算子范数。确实对数平均的导数是权平均，
再微分是二阶项和加权协方差，固定格、固定指数权的密度有界。
一阶导数各行的代表向量 $\zeta$ 有空间上确界界，因卷积核的一范数
及低投影秩有界。并有 $H\zeta=\zeta$。
初态四矩有界，按[真实短时估计](../analysis/SPEED_ZH.md)
$$
 \sup_{s\le1} E_z Q(X_s)\le C,\quad E_z\|X_s-z\|^2\le Cs,
 \quad E_z\|J_{0,t}e-e\|^2\le Ct^2.
$$
最后一项对固定块的基向量同样成立，因为
$\|J_s e\|\le C(1+\sqrt{Q(X_s)})$，
$J_{0,t}e-e=\int_0^t J_{s,t}J_s e\,ds$。
在 $E_z\partial g(Y_t)[J_{0,t}e-e]$ 中先将导数换回初态，
由二阶界代价 $O(t^{3/2})$。
对初态一行 $\zeta$ 有
$\|J_l^\top\zeta\|\le C(1+\sqrt{Q(X_l)})$，
主动部分用散度与带限的一阶二范数界。
故在上面时间积分中用
$J_{s,t}-I=\int_s^t J_l J_{s,l}dl$ 配对 $\zeta$，
换传播为恒等的代价至多 $Ct^2$。
最后，$\zeta,e$ 空间有界，$\nabla e$ 有界，
$$
 E_z|\langle\zeta,(J_s-Db(z))e\rangle|
 \le C E_z[(1+\|X_s\|+\|z\|)\|X_s-z\|]\le C\sqrt s .
$$
这证 (7)。只在与固定空间有界探针配对时换传播，不要求真流的算子范数
在零时有统一连续模。

对 (7) 沿候选线段积分，主项给 (6) 乘 $t$，
故第一种读数有 (5)。第二种再以 $\alpha e^{-\alpha t}$ 积分。
一单位内误差至多 $C\alpha^{-3/2}$，一单位外由
$\|\partial P_t g\|\le Ce^{\beta t}$ 控制尾项，
主项系数为 $\alpha^{-1}+O(e^{-\alpha})$，故仍有 (5)。
上述真流界同时给两种 $\bar Z$ 的 Lipschitz 界。
由半群鞅等距，任意确定初态
$$
 E_z\|g(Y_t)-P_t g(z)\|^2\le C D\int_0^t e^{2\beta r}dr.
$$
第一种直接用它，第二种用 Minkowski 及 $\alpha>\beta$。
于是两种读数的真未来热浴误差均为 $O(D)$。

## 3. 方向增量与一帧条件预测

全方差给
$$
 \mathcal D_Z=V E\|\bar Z(X)-\mathsf C\bar Z(X)\|^2+
                  V E\|Z-\bar Z(X)\|^2 .
$$
第二项有界。第一项用给定 $Y$ 的两份条件独立 $x,x'$，
由全局 Lipschitz 上界、(5) 及补集的指数小矩，介于
$cH_B-C$ 和 $CH_B$ 之间。[真实双帧定理](../../collective_0101/analysis/RAW_ZH.md)
完成 (2)。这一步也说明 (3) 用到的正反时间配对没有引入可逆性假设。

还可显式读取初态块。在上述固定球上选
$\widehat x$ 最小化 $\|\bar Z(Y_0+u)-Z\|$，有可测选择，例如对逐渐加密
的有限网格取近似最小点后逐坐标选择聚点。
由 (5)，在好集合内及 $x$ 在球内时
$c_0\|\widehat x-x\|\le 2\|Z-\bar Z(X_0)\|$。
其余事件用球半径和指数尾。因此
$$
 V E\|\widehat x-x\|^2\le C,\quad
 \left|\sqrt{V E\|\widehat x-E[\widehat x\mid Y_0]\|^2}
                     -\sqrt{H_B}\right|\le C .
$$
这里只是限定第二次读数维数，估计量使用原转移律。式 (4) 的右边
本身仍可能随体积增长，尚未判定两个深点的实际增长阶。
