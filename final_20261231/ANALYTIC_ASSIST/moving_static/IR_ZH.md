# 原尖球模型的红外结构因子与固定有限尺寸比

本篇仅在[体积一致对数 Sobolev 界](../moving/UNIFORM_ZH.md)成立的固定质量窗作结论。沿用原三维 M1 的归一化，固定驱动和零外场不变，$V=R^3$，$D=1/V$。设 $e_k(y)=e^{ik\cdot y}$，$k\in R^{-1}\mathbb Z^3$，$|k|\le1$，空间平均记 $dy$。定义真正中心化的结构因子
$$
 S_R(k)=V E_\mu|f_k-E_\mu f_k|^2,\qquad f_k(X)=\int e_k(y)X(y)\,dy .
$$

**结论。** 在该窗内存在体积和质量无关的 $c,C,\alpha>0$，使充分大盒满足
$$
 c\le S_R(k)\le C\quad (|k|\le1),\qquad
 |S_R(k)-S_R(k')|\le C |k-k'|^\alpha
 \quad (|k|,|k'|\le1/2).                                             \tag{1}
$$
特别地，零模与第一壳的比值型二阶矩长度满足 $\xi_R/R\to0$。这一步直接处理了原尖球边界。没有把结构因子的上界当成连续性，也没有假设原投影在四范数上一致有界。

证明思路是跟踪标量半群的场 Hessian 的四次迹。对尖球平移时进出球壳的切向分量，用这个迹与壳厚共同控制。下文所有随机量均来自真稳态与真半群。

## 1. 真实稳态和有限时导数

写 $P$ 为原物理球投影，$P_t$ 为标量半群，$K=-\Delta$，$\mathcal L$ 为生成元，$G=I-.065K$。$c,C$ 可逐式改变，依赖于该窗的统一常数。由对数 Sobolev 界有
$$
 \operatorname{Var}_\mu F\le CD E\|\partial F\|^2,\qquad
 E X(y)^2 |F|^2\le C E |F|^2+C D E|\partial F|^2 .                    \tag{2}
$$
第二式适用于标量或有限维向量。确实，对点值 $X(y)$ 有 $D\|\partial X(y)\|^2=N/V\le4.4$，$N$ 为实维数，稳态均值由已知二阶矩控制。对其指数矩用对数 Sobolev 后按指数参数积分，得一致次高斯尾，特别是 $E\exp(c X(y)^2)\le C$。对 $|F|^2$ 用熵变分式，应用对数 Sobolev 和 $|\partial|F||\le|\partial F|$ 即得。零至二阶空间导数的点值同样有一致任意阶矩，由尖球内 $|k|\le1$ 和空间平移不变性可得。

(1) 的上界是 (2) 的直接应用。下界用稳态 Itô 等式
$$
 -\Re E[(\overline{f_k}-E\overline{f_k})\,\mathcal L f_k]=D .
$$
有 $E\mathcal L f_k=0$ 及 $E|\mathcal L f_k|^2\le CD E\|Db(X)^T e_k\|^2\le CD$，最后一式用漂移公式、$P$ 的二范数收缩和上述矩界。因此 Cauchy 给 $S_R(k)\ge c$。

令 $u_t^k=\partial P_t f_k$，复函数按实虚分量延拓。由
$\partial_t u=(\mathcal L+Db^T)u$ 和[漂移配方](../response/RESPONSE_ZH.md)得 $E\|u_t^k\|^2\le C e^{2\beta t}$。平稳平方恒等式及 (2) 给
$$
 S_R(k)=2\int_0^T E\|u_t^k\|^2dt+ V\operatorname{Var}_\mu(P_T f_k),
 \qquad V\operatorname{Var}_\mu(P_T f_k)\le C e^{-cT}.                  \tag{3}
$$
所有微分和能量计算均可先在固定盒、固定时间做。共同度量给一阶变分流确定上界，逐阶变分方程中的二、三阶漂移导数至多线性增长，配合径向矩估计给高阶变分流的任意固定阶矩。因此可经截断进行生成元与微分交换以及下面的稳态积分。

## 2. 场 Hessian 的四次迹界

在本节取 $f_k$ 的任一实分量，令 $u=\partial P_t f$，$W=\partial^2 P_t f$，$A=G^{1/2}W G^{1/2}$。这里 $W,A$ 是实对称矩阵。记
$$
 Z=D E\operatorname{tr} A^4,\qquad
 B=D^2 E\sum_i\operatorname{tr} A^2(\partial_i A)^2 .
$$
我们将证明 $Z\le C e^{Ct}$，初值 $Z(0)=0$。先列两个工具。

若 $d_y$ 是点值再生向量，则 $\|d_y\|^2=N$ 且 $\int d_y d_y^Tdy=I$。对任意不依赖场的实向量族 $g_y$ 满足 $\|g_y\|^2\le CN$，$\int g_y g_y^Tdy\le CI$，有
$$
 D^2 E\int |Ag_y|^4dy\le C Z,\qquad
 D E\int X(y)^2|A^2g_y|^2dy\le C(Z+B).                                 \tag{4}
$$
首式由 $|Ag_y|^4\le |g_y|^2 |A^2g_y|^2$。次式对 $A^2g_y$ 用 (2)，再用
$\|\partial_i(A^2)\|_{\rm HS}^2\le4\operatorname{tr} A^2(\partial_i A)^2$。
$G^{1/2}d_y$ 以及 $G^{1/2}\nabla_j d_y$ 均满足要求。首式用 $W$ 代替 $A$ 同样成立，因为 $G^{-1/2}$ 算子范数有统一上界。

对实 $F$ 用 (2) 于 $F^2$，经 Young 得
$$
 E F^4\le 2(E F^2)^2 + C D^2 E|\partial F|^4 .
$$
用 $F=u(y)$ 和 $\partial F=W d_y$，由 (4) 得
$$
 E\int |u|^4dy\le C(e^{Ct}+Z).                                          \tag{5}
$$
这里用到 $\sup_y E|u(y)|^2\le C e^{2\beta t}$。复向量 $u_t^k$ 在平移场后是相位因子乘相应平移，因稳态和动力学平移不变，故其二阶矩在空间恒定，实分量的二阶矩由该值上包。

写 $J=G^{-1/2}Db\,G^{1/2}$，则
$$
 \partial_t A=\mathcal L A+J^T A+A J+F,\qquad
 F=G^{1/2}\langle u,D^2b\rangle G^{1/2}.
$$
漂移配方给 $J+J^T\le2\beta I$。对 $Z$ 微分，$J$ 项至多 $8\beta Z$，$\mathcal L$ 项至多 $-4B$。后者由平稳性积分 $\mathcal L\operatorname{tr}A^4$ 得到，每个 $Q=\partial_i A$ 给出的二阶组合是
$2\operatorname{tr}A^2 Q^2+\operatorname{tr}A Q A Q\ge\operatorname{tr}A^2 Q^2$。

对 $F$，直接微分得
$$
 \langle u,D^2 b[h,l]\rangle
 =-\tfrac13\int X u h l\,dy+2a\int u\nabla h\cdot\nabla l\,dy .
$$
三次项对 $D|E\operatorname{tr}A^3 F|$ 的贡献，取 $g_y=G^{1/2}d_y$，用 $|g_y^T A^3 g_y|\le |A^2g_y||Ag_y|$，得到上界
$$
 C\left(D E\int X^2 |A^2g_y|^2dy\right)^{1/2}
  \left(D E\int |u|^2 |Ag_y|^2dy\right)^{1/2}
 \le C (Z+B)^{1/2}\big[Z(e^{Ct}+Z)\big]^{1/4}.
$$
主动项逐方向换为 $g_y=G^{1/2}\nabla_j d_y$，首括号内去掉 $X^2$，同样受控。吸收 $B$ 后得 $Z'\le C Z+C e^{Ct}$，证毕。整个估计没有用尖球的四范数乘子界。

## 3. 薄壳和频率平移

回到复向量 $u_t^k$。式 (5) 可用于 $T u_t^k$，其中 $T$ 在保留空间内作用，由有界 Fourier 乘子与单个频率平移复合并投回保留球，符号模长至多常数。实际上对应的点值测试为 $T^*d_y$，满足 (4) 的条件，实虚部分开即可，二阶矩在空间仍恒定，因为一次频率平移只改变相位。因而
$$
 E\|T u_t^k\|_4^4\le C e^{Ct}.                                         \tag{6}
$$

若 $\Pi$ 投影到保留球内一组不含 $\pm k$ 的频率，模数为 $m$，则
$$
 E\|\Pi u_t^k\|^2\le C e^{Ct}(m/V)^{1/2}.                              \tag{7}
$$
确实 $E u_t^k$ 仅在 $k$ 上。可用该频集及其反射的并使投影实化，对实虚部用 (2)。右边由 $CD E\operatorname{tr}(\Pi W^2)$ 上包，迹 Cauchy 后用 $D E\operatorname{tr}W^4\le C Z$。宽度 $r$ 的球面壳包含至多 $CV(r+R^{-1})$ 个频率，由各格点外包小立方体即可。

取 $|k|,|k'|\le1/2$，$q=k'-k$，$0<r=|q|\le1/8$，故 $R^{-1}\le r$。用 $M_q$ 表示空间乘 $e_q$，设 $u=u_t^k$，$v=P M_q u$，$w=u_t^{k'}-v$，$z=(I-P)M_q u$。对带限向量写未投影的伴随漂移
$$
 L_X h=(-9K+\beta)h-X^2h/6-2a\,\nabla\cdot(h\nabla X).
$$
于是 $Db^T=P L_X$，且
$$
 (\partial_t-\mathcal L-Db^T)v
 =P[M_q,L_X]u + P L_X z - P M_q(I-P)L_X u .                            \tag{8}
$$
在 $w$ 的能量估计中，将右边与 $G w$ 配对。第一项的均方根至多 $C e^{Ct}r$，因为二阶导数的交换只出 $q\cdot\nabla u$ 与 $|q|^2u$，主动项只出 $q\cdot\nabla X\,u$，用 (6) 即可。第二项的配对把 $L_X$ 移到 $Gw$ 上，有
$$
 E\|L_X^*Gw\|^2+ E\|L_Xu\|^2\le C e^{Ct},
$$
由 (6) 对 $Gw,\nabla Gw,u,\nabla u$ 的估计和场导数矩界得到。$z$ 的平方期望由 (7) 至多为 $Ce^{Ct} r^{1/2}$。第三项只在球内贴边宽度 $r$ 的薄壳有贡献，$Gw$ 在该壳的平方期望亦至多 $Ce^{Ct} r^{1/2}$，因为 $v$ 的相应频率来自原球内宽度至多 $2r$ 的壳。故 (8) 三项的配对期望绝对值之和至多 $C e^{Ct}r^{1/4}$。

$w(0)=0$，原稳态积分和共同度量的上界遂给
$$
 \frac d{dt}E\|w\|_G^2\le 2\beta E\|w\|_G^2+C e^{Ct}r^{1/4}.
$$
积分并加回 $z$ 得 $E\|u_t^{k'}-M_q u_t^k\|^2\le C e^{Ct}r^{1/4}$。由 (3) 和 Cauchy，
$$
 |S_R(k')-S_R(k)|\le C e^{C T}r^{1/8}+C e^{-cT}.
$$
取 $T$ 为足够小的固定正数乘 $\log(1/r)$ 即得 (1)。较大 $r$ 直接用上界。

## 4. 任意时间滞后和任意趋零波数尺度

设 $C_R(k,t)=V E_\mu[(P_t f_k-E_\mu f_k)\overline{(f_k-E_\mu f_k)}]$，$t\ge0$。对两个因素同时作用 $P_s$，以不变性和平方恒等式的极化求导，再对 $s$ 积分，得
$$
 C_R(k,t)=2\int_0^\infty E_\mu\langle u_s^k,u_{s+t}^k\rangle\,ds
$$
其中内积对首项取共轭。由 (2)–(3)，$|C_R(k,t)|\le C e^{-ct}$，并且上式 $s\ge T$ 的余项由 Cauchy 至多 $C e^{-cT}$，一致于 $t$。当 $t\le T$ 且 $s\le T$ 时，对两项梯度同时用 (8) 之后的频率平移估计，$M_q$ 保持内积，故两个波数的积分差至多 $Ce^{CT}r^{1/8}$。当 $t>T$ 直接用时间衰减。照前选择 $T$，并以 (1) 的正下界归一，缩小 $\alpha$ 后有
$$
 \sup_{t\ge0}\left|
 \frac{C_R(k,t)}{S_R(k)}-\frac{C_R(k',t)}{S_R(k')}\right|
 \le C |k-k'|^\alpha,\qquad |k|,|k'|\le1/2.
$$

因此任取 $L_R\to\infty$ 及固定 $b>0$，均有
$$
 \sup_{|k|\le b/L_R}\left|\frac{S_R(k)}{S_R(0)}-1\right|
 \le C (b/L_R)^\alpha\to0 .
$$
即使 $R/L_R\to\infty$，也排除了在 $kL_R=O(1)$ 上出现非恒定的归一化两点结构因子极限。任取发散的时间尺度，在其固定正倍数处，归一化两点时间相关一致趋于零。这些是两点函数的结论，没有假定存在缩放极限。

## 5. 对临界判定的意义

若 $\bar S_R$ 为第一 Fourier 壳上结构因子的平均，则 $|S_R(0)/\bar S_R-1|\le C R^{-\alpha}$。故二阶矩比值为实数时，
$$
 \frac{\xi_R}{R}
 =\sqrt{S_R(0)/\bar S_R-1}\le C R^{-\alpha/2}
$$
在这里的物理坐标归一化下成立。将 $1/R$ 换成渐近相同的离散动量不影响结论。即使比值落在 1 以下，取绝对差仍满足同一上界。于是该窗内不能沿 $R/\xi_R$ 固定为有限正数的第一壳路径进入临界区。也没有发散的中心化场易感度或弛豫时钟。

Hölder 连续性不保证二阶导数一致有界，不能用来排除 $\xi_R=o(R)$ 但无界的比值长度，也不能用来声称实空间关联指数衰减。本篇并未覆盖对数 Sobolev 统一窗之外的质量。无新增物理积分或确认集访问。
