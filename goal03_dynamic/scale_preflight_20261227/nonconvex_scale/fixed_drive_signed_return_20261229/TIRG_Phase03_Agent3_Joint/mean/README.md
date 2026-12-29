# D-B02 · 从多组线性化滤波器回到同一真实低历史

本节处理原固定宽度的**物理最外层**。条件为 [上轮真实薄壳收缩窗](../../TIRG_Phase03_Agent3_Current/critical/gain.md)，包括质量窗，且 $R$ 充分大。下面的 $M$ 是同一低历史的公共预测过程，$M_e$ 才是二次测试矩阵。所有估计在一个真实前向驱动符号臂上使用，真实低历史 $\mathcal L_t$ 不包括高场的编码。写 $\ell=\log(eR)$。记号 $\lesssim_*$ 只省略常数和固定次 $\ell$，不省略 $R$ 的正幂。

## 1. 归一化和接口

本文用快时间 $t=R^2 t_{\rm eng}$，工程场高、低分量为 $H,L$。空间测度归一，$D=\partial_x/R$。两套真实噪声为独立的 $\sqrt2\,dB/R$。用 $f(x),g(x)$ 表示给定当前 $L$、高场为 $x$ 时的高、低漂移，已除 $R^2$。令
$$
 A_x=\partial_x^{\rm high} f(x),\quad D_x=\partial_x^{\rm high} g(x),\quad
 \psi_x=(L+x)/\sqrt R .
$$
下标区分状态导数和空间导数。任意基点 $x$、壳向量 $v$ 满足
$$
 \langle v,A_x v\rangle\le-c|v|^2-c\|\psi_x v\|_2^2,\qquad
 \|v\|_4+\||Dv|\|_4\le C R^{1/4}|v| .                      \tag{1}
$$
前式还可沿线段积分。两式与本节的质量假设详见上轮 gain.md 的 (2)–(3)，即原球三维、固定宽度 $w$ 的最外增量壳及其子空间，$-1\le r_R/R^2=\tilde r\le C$，$n=\dim H\le C_w R^2$。这里及以下 $|\cdot|$ 是实坐标欧氏范数，等于空间二范。

对每组编码，记 $z$ 为带脉冲状态，$h$ 为同一线性化下**无跳**的高斯滤波均值，$P/R^2$ 为两者共用的高斯协方差。$P$ 连续，即使 $z$ 跳跃。定义 $K=P D_z^\top$，
$$
 P'=A_zP+PA_z^\top+2I-KK^\top/2,\qquad
 dh=[f(z)+A_z(h-z)]dt+\tfrac12 K[dL-(g(z)+D_z(h-z))dt].       \tag{2}
$$
$P\preceq C I$ 由 (1) 对最大特征值和初始常数上界得到。记 $\pi$ 为真实未编码未倾斜低历史后验，$m=\pi H$，$\Sigma=\pi[(H-m)(H-m)^\top]$，$G=R^2\operatorname{Cov}_\pi(H,g)$。因而在**原律**下
$$
 dL=\pi g\,dt+\sqrt2\,dI^0/R,\qquad
 dm=\pi f\,dt+G\,dI^0/(\sqrt2R).
$$

为说明接口，列出本节实际使用的输入。窗口长为固定倍数的 $\ell^2$。可在更长窗口烧入后，只取末端长度 $T\asymp\ell^2$，时间原点移至该段开头。下文若需再取半段，仍有相同级别的长度。

1. 设 $Q$ 为真实联合路径按任一 $0\le W\le1$、$E W\ge \exp(-C\ell^2)$ 归一化的倾斜。用 $\mathcal H_t$ 表示低历史及已读脉冲，$\widehat\pi_t$ 为该信息下 $Q$ 的真实条件律。编码消息在确定性网格依次读入。需要
$$
 E_Q\big[\mathcal D(\widehat\pi_t\|N(h_t,P_t/R^2))+
          \mathcal D(\widehat\pi_t\|N(z_t,P_t/R^2))\big]\lesssim_* R .
                                                               \tag{3}
$$
$\mathcal D$ 表示 KL。任意确定性 $t$ 取同一估计，按需在离散网格取左右极限。只需在未触发编码失败时计入，失败的概率和矩按主文另付。
2. 在 $\mathcal H$ 下写 $dL=\beta\,dt+\sqrt2\,dI/R$，$\Delta_h=\beta-g(z)-D_z(h-z)$。编码 KL 演化中的低漂移耗散给
$$
 E_Q\int_0^T |\Delta_h|^2 dt\lesssim_* 1/R.                     \tag{4}
$$
若只给出带固定指数记忆的版本，在该段内分单位区间相加即可。此外令 $\Delta_0=\beta-\pi g$。**此项可直接由信息费得到**。给定整段编码后的低路径相对原低历史路径的平均熵至多 $\mathcal D(Q\|\mathbb P)+H_Q(\mathrm{码})$。这是先对低路径作数据处理，再加上条件互信息。按[脉冲证明](../pulse/README.md)给烧入段的码也计费。按低路径 Girsanov 能量及可选投影，
$$
                  E_Q\int_0^T|\Delta_0|^2dt\lesssim_* 1/R      \tag{5}
$$
只需上述信息费为 $O(R\ell^C)$。即便只关心一组非负终点权，也不能把 $\beta$ 自动写成 $\pi g$。

## 2. 两个任意线性化代理的增益稳定性

公共 $S$ 以真实 $m$ 为基点，$S(0)=I$，
$$
 S'=A_m S+SA_m^\top+2I-K_0 K_0^\top/2,\qquad K_0=S D_m^\top .
$$
记 $V=\operatorname{tr}(S^{-1}P)-n-\log\det(S^{-1}P)$，$B=S^{-1}-P^{-1}$。直接微分并循环移项得
$$
\begin{aligned}
 V'={}& -2\|B P^{1/2}\|_{\rm HS}^2
   +2\langle BP^{1/2},(A_z-A_m)P^{1/2}\rangle_{\rm HS}\\
 &-\tfrac12\|S^{-1/2}(K-K_0)\|_{\rm HS}^2
   +\tfrac12\|(D_z-D_m)P^{1/2}\|_{\rm HS}^2.                     \tag{6}
\end{aligned}
$$
没有假定 $P,S$ 或状态导数对易。因 $P,S\preceq CI$，首项可留出 $-cV$。确实在 $X=P^{1/2}S^{-1}P^{1/2}$ 上，$\|BP^{1/2}\|_{\rm HS}^2=\operatorname{tr}[(X-I)P^{-1}(X-I)]$。当 $X$ 本征值 $x<1$ 时，对应本征向量 $v$ 满足 $v^\top P v\le C x$，故 $v^\top P^{-1}v\ge 1/(Cx)$。逐项使用 $x-1-\log x\le (x-1)^2/x$，在 $x\ge1$ 时用 $(x-1)^2$ 即可。于是
$$
 V'+cV+c\|K-K_0\|_{\rm HS}^2
      \le C(\|A_z-A_m\|_{\rm HS}^2+\|D_z-D_m\|_{\rm HS}^2).       \tag{7}
$$

令 $d=z-m$。完整高、低导数之差在壳单位向量 $v$ 上是下面表达式在原球内的投影，
$$
 -\psi_m d v/(3\sqrt R)-d^2 v/(6R)+18\tilde g\, Dd\cdot Dv/\sqrt R ,
$$
其中 $\tilde g=\pm .02\sqrt3$。对壳正交基 $v_j$，$\sum_j |v_j(x)|^2+\sum_j |Dv_j(x)|^2\le C R^2$，由扩大到整壳的平面波基即得。因此 (7) 右侧至多
$$
                 CR(|d|^2+ \|\psi_m d\|_2^2+\|d\|_4^4/R).       \tag{8}
$$

## 3. 公共预测过程和带权稳定性

只用真实低历史构造
$$
   dM=f(M)dt+\tfrac12 K_0(dL-\pi g\,dt),\qquad M(0)=m(0).
$$
该过程与编码无关。原律下 $Y=M-m$ 满足
$$
 dY=[f(M)-f(m)-\pi N_m]dt+(K_0-G)dI^0/(\sqrt2R),
 \quad N_x=f(H)-f(x)-A_x(H-x).
$$
原 [中心迹估计](../../TIRG_Phase03_Agent3_Current/critical/drift.md) 给 $\int_0^T(\pi\|\psi_m (H-m)\|^2+\|G\|_{\rm HS}^2/R^2)dt\lesssim_*1$，失败概率可取 $\exp(-\ell^k)$，$k$ 为任意预先指定常数。理由是单位快窗的停前剩余条件期望为常数，按每次累计超过两倍常数停一次，条件 Markov 给几何尾。原中心矩例外是指数小。由同文第 1 节 $\int|\pi N_m|^2dt\lesssim_*1$，只需停前固定阶中心矩及 Cauchy。取迹得 $\int\|K_0\|_{\rm HS}^2/R^2\lesssim_*1$。由 (1) 和 Itô，
$$
 \sup |Y|^2+\int_0^T\|\psi_m Y\|_2^2dt\lesssim_*1             \tag{9}
$$
同样具有任意上述尾。具体地，停在 $\sup |Y|\le B$ 和总噪声二次变差 $\le L$，平方过程的鞅变差至多 $4B^2 L$，鞅超过 $B^2/4$ 的概率至多 $\exp(-cB^2/L)$，取足够大的对数幂 $B$ 即可。$\int_0^1(a+sb)^2ds\ge a^2/4$ 使 (1) 保留上述带权积分。这些原律例外可转移到约定的任意倾斜。

在 $\mathcal H$ 下，$X=h-M$，$q=z-h$ 满足
$$
 dX=[f(h)-f(M)-N_z(h)+\tfrac12(K\Delta_h-K_0\Delta_0)]dt
       +(K-K_0)dI/(\sqrt2 R),\quad N_z(h)=f(h)-f(z)-A_z(h-z).
$$
这里 $N_z(h)$ 是代理自己的非线性差。下式由 $\|q\|_4^2\le C\sqrt R|q|^2$ 和 (1) 逐项展开，
$$
 |\langle v,N_z(h)\rangle|
      \le C |q|^2\{\|\psi_z v\|_2+(1+|q|)|v|\}.               \tag{10}
$$
类似地对任意基点 $y$，
$$
 |\langle v,(A_x-A_y)w\rangle|
 \le C\big[(|x-y|+|x-y|^2)|v|+|x-y|\|\psi_y v\|_2\big]|w|.     \tag{11}
$$
其中三次势差在 $\psi_y v$ 后用两次壳四范，主动差在 $v$ 后对两个导数同样估计。

以下条件先写成停前形式。取固定大对数幂 $L_*$，在 $|h-m|+|z-m|+|M-m|\le L_*$ 的区间内，置 $W_s=(I-s(P+S))^{-1}$，$0<s\le s_*\ll (1+L_*)^{-4}$，令 $v=W_s X$。用 $W_s'=s W_s(P'+S')W_s$ 计算 $X^\top W_s X$ 的漂移。记 $\bar A$ 为 $M,h$ 之间的平均高 Jacobian。线性部分恰为
$$
 2v^\top\bar A v+2s v^\top[(A_z-\bar A)P+(A_m-\bar A)S]v
 +4s |v|^2-\tfrac{s}{2}(|K^\top v|^2+|K_0^\top v|^2).
$$
对第二项使用 (11)，以线段上 $\psi_y v$ 的平方积分吸收。该积分还从下控制 $\|\psi_m v\|^2/8-C L_*^2 |v|^2$，故缩小带权耗散系数到 $c/(1+L_*^2)$ 后，可同时保留常数强收缩和带权项。由 (10) 和 Young，得
$$
 \frac{d}{dt} E_Q |X|_{W_s}^2+
 c E_Q |X|_{W_s}^2+c(1+L_*^2)^{-1}E_Q\|\psi_m W_s X\|^2
 \lesssim_* E_Q(|q|^2+|\Delta_h|^2+|\Delta_0|^2+R^{-2}\|K-K_0\|_{\rm HS}^2).
                                                               \tag{12}
$$
这里取 $s^{-1}\lesssim_*1$。停前表达式在退出时把能量置零，增加的跳跃非正。特别地，$K$ 和 $K_0$ 自身可能具有大的算子范数，负的两个平方项避免了放大漂移费用。

### 由若干权重回到未加权的向量

取 $N=\lceil C_*\ell\rceil$，在 $[s_*/N^2,s_*]$ 上用 $N+1$ 个 Chebyshev 极值点 $s_j$ 作零点外推，权重 $a_j$。有 $\sum|a_j|\le C$，因为外推点在节点区间外，Lagrange 权交替，和等于 $|T_N(-(1+N^{-2})/(1-N^{-2}))|\le C$。在 $[0,s_*]$ 上用 Neumann 级数截至 $N$，给
$$
 \|I-\sum a_j W_{s_j}\|_{\rm op}\le C 2^{-N}.
$$
由真实径向尾及薄壳乘积界，停前 $\|\psi_m u\|_2\le R^C|u|$，取 $C_*$ 足够大，使误差为任意预定的负幂乘 $|u|$。因此对 (12) 各节点求和并缩小带权项常数，可以把 $\sum_j\|\psi_m W_{s_j}X\|^2$ 换成 $c\|\psi_m X\|^2-R^{-10}|X|^2$。同样方法适用于 $I-sP$，不需要 $P$ 与场乘法对易。

## 4. 闭合与输出

高斯 KL 至少为均值差的 Mahalanobis 范数平方之半。两次使用 (3)，得 $E_Q|q_t|^2\lesssim_*1/R$。停前 $\|\psi_m\|_4\lesssim_*1$，因为 $\psi_H$ 有真实四次势尾，$\|\psi_H-\psi_m\|_4\le CR^{-1/4}|H-m|$，也可由低历史下的条件 Jensen 与 Doob 得到。故
$$
 E_Q\int\|\psi_m q\|^2dt\lesssim_* R^{1/2}\int E_Q|q|^2dt\lesssim_*R^{-1/2}.
$$
代 $d=X+Y+q$ 到 (8)。在 (12) 的节点和上加足够大固定对数幂乘 $R^{-2}E_Q V$ 的微分不等式 (7)，吸收增益差。乘子造成的反向费用为 $O(\ell^C/R)$ 乘 $|d|^2+\|\psi_m d\|^2+|d|^4$。$X$ 部分可由 (12) 左侧吸收，已知的 $Y,q$ 部分由 (9) 和上式控制。以 $e^{-c'(T-t)}$ 积分，$0<c'\ll c$ 固定。初始 $V$ 若 $P\succeq R^{-C}I$ 至多 $O(R^2\ell)$，被指数遗忘。该下界由 Riccati 最小本征值处比较 $p'\ge 2-2\|A_z\|p-\|D_z\|^2 p^2/2$ 得到，在有多项式系数界的成功窗口内提前一单位启动即可。常数 $c$ 不随 $L_*$ 缩小。得到
$$
 E_Q |h_T-M_T|^2+
 E_Q\int_{T/2}^T\big[|h-M|^2+\|\psi_m(h-M)\|^2+
                 R^{-2}\|K-K_0\|_{\rm HS}^2\big]dt
 \lesssim_*1/R .                                                \tag{13}
$$
积分版本是在 $[T/2,T]$ 上逐单位窗重复带指数权的估计，再相加。右侧只多固定对数幂。

对任意低历史已知单位向量 $v_T$，对 $\mathcal H_T$ 条件使用高斯指数倾斜不等式。由于 $P_T\preceq C I$，测试 $c R^2(v_T\cdot(H-h_T))^2$ 得
$$
 E_Q (v_T\cdot(H_T-M_T))^2\lesssim_*1/R .                        \tag{14}
$$
具体地取 $c<1/(4\sup\|P\|)$，该测试的指数在参照下积分至多 $\sqrt2$。先在存活集上用 KL 变分式、(3)、(13) 和平方三角不等式，再按第 5 节去停。在 (14) 中 $v_T$ 也可依赖码。若 $W,v_T$ 都只依赖原低历史，真实条件方差不变且最优中心为 $m_T$，故
$$
 E[W\,v_T^\top\Sigma_T v_T]\lesssim_* E W/R.                    \tag{15}
$$
这里及以下 $M_e$ 为壳上算子范数不超过一的实矩阵。取真实协方差的任意可测最大本征向量即可，亦可取 $v_T=M_e m_T/|M_e m_T|$（零时任取）。径向尾与条件 Jensen 给 $|m_T|^2\le C R$，例外指数小。对上游任一原电影标记 $U$ 取 $W=|u_T|^2=|E[U|\mathcal L_T]|^2$（$|U|\le1$，复数标记的 $u^2$ 指模方），超小概率情形用多项式二矩直接定价，得到原 D-B02 主目标
$$
 \boxed{E[u_T^2\,m_T^\top M_e^\top\Sigma_T M_e m_T]
     \lesssim_* E[U^2]+O(R^{-\infty}).}                         \tag{16}
$$
按任意确定性非负单位质量的快核积分，费用不变。$p_B,J_B$ 的原始定义保持不变，混合标记以 Cauchy 分开。加上已证的中心二次部分，完整物理二次条件方差的 $u^2$ 加权积分至多 $p_B^2 R^{-2}\ell^C$ 加超多项式小项，相应条件协方差的两电影费用为 $p_BJ_B R^{-1}\ell^C$ 加同类小项。此处没有将不同低历史之间的条件均值变化交给隐藏方差承担。

## 5. 停止、空间四次势尾与失败事件

前四节的估计使用了一些高概率界。下面给出统一验证，特别说明先验控制 $|h-m|$ 时为何用 (3) 足够。时间按第 1 节烧入后重新起算。属于低历史的局部化也可加入 $\mathcal H$。凡有编码失败标记，从收到该标记时起置能量为零，成功标记后的条件律按收到的信息重新计算。其余真实尾事件只用于删掉期望中的坏集，不改变任何条件律。

**真实四次势。** 在空间均值归一的三维环面，写 $\psi=(L+H)/\sqrt R$。它的快漂移为 $-\nabla F+a$，扩散系数 $\sqrt2/R^{3/2}$，其中梯度是球内坐标梯度，
$$
 F=1+C_0+\tfrac92\|D\psi\|_2^2+\tfrac{\tilde r}2|\psi|^2
       +\|\psi\|_4^4/72,\qquad a=9\tilde g\,\Pi|D\psi|^2 .
$$
可取 $C_0$ 固定，使 $F\asymp 1+\|\psi\|_4^4$。标准带限 Bernstein 给 $\|D\psi\|_4\le C\|\psi\|_4$（用等于一的光滑加宽截断，其缩放导数卷积核有一致一范）。故 $|a|^2\le C F$。当 $F$ 大时，$\psi\cdot\nabla F\ge c F$，从 $|\psi|^2\le C\sqrt F$ 得 $|\nabla F|^2\ge c F^{3/2}$。球内 Fourier 对角核 $\le CR^3$，所以 $\operatorname{tr}\nabla^2F/R^3\le C(1+|\psi|^2)$。对充分小固定 $\epsilon>0$，生成元满足
$$
 {\cal A}\exp(\epsilon R^3 F)\le -\exp(\epsilon R^3 F)+\exp(C R^3).
$$
先取递增凹截断的平稳平均，再以大常数水平停时，给出整个窗的 $\sup F$ 常数尾 $C e^{-c R^3}$，同样可将水平增加到任意大常数并相应提高指数。对 $m$，条件 Jensen 给 $\|\psi_m(t)\|_4^4\le E[\sup_s\|\psi(s)\|_4^4\mid\mathcal L_t]$，对右侧的指数使用 Jensen 和 Doob 即可。此证明没有在锐切投影上使用一致的四范算子界。

**两个均值的粗界。** 先在每个确定时刻考虑
$B_t=\{ |q_t|>R^{-1/4},\ \mathrm{live}\}$，同样考虑消息前的值。若其原概率不小于 $\exp(-A\ell^2)$，用 $W=1_{B_t}$ 的 (3) 将得到 $R^{-1/2}\le C_A\ell^{C_A}/R$，对足够大 $R$ 矛盾。于是任意预设 $A$ 都能排除这种概率。这里倾斜后保持 $z,h$ 的定义，不重新按 $Q$ 定义代理。由真实中心矩的 $p=2\lceil R^2\rceil$ 界，在同一网格上还可取 $|H-m|\le C$，失败概率 $O(e^{-cR^2})$。烧入后的脉冲阈值给成功时 $|H-z|\lesssim_*1$。因而在包含编码时刻两端的任意多项式细网格上，$|h-m|+|z-m|\lesssim_*1$，例外仍可取任意上述 $A$。

连续填补只需常数余量。先在 $|h-m|+|z-m|$ 达到两倍上述上界时停。由带限 Bernstein、径向界、$\|P\|\le C$，以及原条件中心矩界，在此之前 $f,g,A,D_z,K,\pi f,\pi g,G$ 所需的欧氏或 HS 范数至多 $R^{C_1}$，$C_1$ 固定。原律下 $z,h$ 在相邻编码之间共用 $K\,dL/2$，漂移至多多项式，$m$ 亦然。对停止过程按坐标使用指数鞅不等式，网格步长小于 $R^{-2C_1-12}$ 即足以将各向量网格内的振荡压在 1 以下，例外 $O(e^{-cR^2})$。网格包含所有确定性编码时刻，跳后值单独处理。结合 (9) 即得 (12) 所用停止失败概率，对任意 $A$ 至多 $O(e^{-A\ell^2})$。初始化的 Riccati 下界也可直接引脉冲篇第 2 节及第 5 节中对逆矩阵的停前多项式界。

**去停。** $M$ 有多项式固定阶上确界矩。事实上 $dY$ 的漂移由收缩和 $\pi N_m$ 控制，$\int\|K_0\|_{\rm HS}^2/R^2$ 有确定的对数幂上界，$\pi N_m,G$ 由径向矩及条件 Jensen 得到多项式积分矩。平方过程的鞅最大不等式与 Young 即给所称上确界矩。故 (13) 对编码量保留成功指标，(14) 删去指标时只涉及真实变量和 $M$，可在原律下用 Cauchy，乘以 $\exp(C\ell^2)$ 再取 $A$ 足够大，代价仍为 $O(R^{-\infty})$。同理适用于下文的真实项。此处不要求失败时的无跳代理仍然稳定。

## 6. 中心 KL 的负项给出真实增益的比较

仅用 (16) 可付条件协方差。以下另付创新中的均值项，仍在同一原壳上。用[脉冲证明](../pulse/README.md)后半窗的附加输入，即仿射漂移与真实受控漂移的差 $r=(r_H,r_L)$ 满足
$$
 E_Q\int |r|^2 dt\lesssim_*1/R.                                  \tag{17}
$$
此处 $r$ 是给定 $\mathcal H_t,H_t$ 后取条件均值的差。实际路径上的未条件化余项与控制也满足 (17)。具体地，脉冲篇 (5)–(8) 保留的耗散给 $E_Q\int(\|\psi_z e\|_2^2+|e|^2)dt\lesssim_*1$，此处 $e=H-z$。后半窗 $U(t)^2\lesssim_*1$，代入该篇 (6)，再加控制能量 $O(\ell^2/R^2)$ 即得。本节中凡含编码的量均按存活计，停止规则用第 5 节的规则。仍记 $\beta$ 为真实 $Q$ 下编码低漂移。

设 $\widehat m=\widehat\pi H$，$\widehat G$ 为真实 $Q$ 编码均值增益，即 $\widehat G=R^2\operatorname{Cov}_{\widehat\pi}(H,b_2)$，其中 $b_2$ 为含控制的条件低漂移。写 $Z=\widehat m-h$，$\bar r=\widehat\pi r$，$U=P^{-1}$。在消息之间
$$
 dZ=(A_z Z+\bar r_H-K\Delta_h/2)dt+
             (\widehat G-K)dI/(\sqrt2 R),\qquad
 \Delta_h=D_z Z+\bar r_L .
$$
令 $D_c=\mathcal D(\widehat\pi\|N(\widehat m,P/R^2))$。由高斯换心
$$
 D_c=\mathcal D(\widehat\pi\|N(h,P/R^2))-\tfrac{R^2}2 Z^\top U Z.
$$
减去末项的漂移前，先记录它恰为
$$
 -R^2|U Z|^2+R^2\langle U Z,\bar r_H\rangle
 +\tfrac{R^2}4(|\bar r_L|^2-|\Delta_h|^2)
 +\tfrac14\|U^{1/2}(\widehat G-K)\|_{\rm HS}^2 .                \tag{18}
$$
用 $U'=-UA_z-A_z^\top U-2U^2+D_z^\top D_z/2$ 和 $UK=D_z^\top$ 直接展开即可。另一方面，KL 公式中相对 score $\rho$ 的后验均值为 $R^2 U Z$。在脉冲篇第 2 节 Young 之前的精确漂移公式中减去 (18)，得到
$$
 \operatorname{drift}(D_c)=
 -R^{-2}\widehat\pi|\rho-\widehat\pi\rho|^2+
 \widehat\pi\langle r_H-\bar r_H,\rho-\widehat\pi\rho\rangle+
 \tfrac{R^2}4\widehat\pi|r_L-\bar r_L|^2
 -\tfrac14\|U^{1/2}(\widehat G-K)\|_{\rm HS}^2 .
$$
只需右侧 Young 后的上界。若使用弱密度，可在同一高坐标卷积后作减法。卷积不改均值、真实均值增益和 (18)，多出的仿射误差按该篇的 $\epsilon$ 费用趋零。

在消息时刻，$P,h$ 连续，$\widehat m$ 的跳跃在跳前信息下均值为零。故 $D_c$ 的条件平均增量至多该消息的条件 Shannon 熵减去
$R^2 E_Q[|\Delta\widehat m|_U^2\mid\mathcal H_-]/2$。若有终止标记，先计入所有标记，再删除终止标记对应的非负 $D_c$，不破坏此上界。相加并用起点 (3)、消息总熵和 (17) 得
$$
 E_Q\int \|\widehat G-K\|_{\rm HS}^2dt+
 R^2 E_Q\sum |\Delta\widehat m|^2\lesssim_* R .                 \tag{19}
$$
跳跃和取跳前仍存活的时刻。这一估计直接来自真实条件律。

现在对 $Z$ 取 $W_s=(I-sP)^{-1}, v=W_s Z$。按第 3 节微分，
$$
 \operatorname{drift}|Z|_{W_s}^2
 =2v^\top A_z v+2s|v|^2-\tfrac{s}2|K^\top v|^2
     +2v^\top\bar r_H-v^\top K\Delta_h
     +\tfrac1{2R^2}\|W_s^{1/2}(\widehat G-K)\|_{\rm HS}^2 .
$$
跳跃的平均费用至多 $C E_Q\sum|\Delta\widehat m|^2$，因为 $W_s$ 连续可预测，删去终止项无害。用 (1)、(3)、(4)、(17)、(19)，并注意 $\|(\psi_m-\psi_z)v\|_2\le C|z-m||v|$，再用第 3 节零点外推，得到
$$
 E_Q\int\|\psi_m(\widehat m-h)\|_2^2dt\lesssim_* 1/R.          \tag{20}
$$

## 7. 消去编码，恢复原低历史增益

取第 1 节所用时间的末段 $J=[T/2,T]$。允许任意原低历史停止时刻 $\tau\in J$，选 $W$ 为 $\mathcal L_\tau$ 可测，仍要求 $EW\ge e^{-C\ell^2}$。在 $t\ge\tau$，以 $Q$ 对 $\mathcal L_t$ 条件化仍是原后验。这是用 $1_{\tau\le t} W$ 的可测性，在确定时刻逐点应用，随后再积分。因此由塔式性质，$\widehat m-M$ 投回原低历史为 $m-M$。先对 $\widehat m-M$ 使用 (13)、(20)，再用 Jensen 得
$$
 E_Q\int_\tau^T\|\psi_m Y\|_2^2 dt \lesssim_*1/R.                \tag{21}
$$
编码停止后丢掉的条件一阶矩可用 $H-M$ 在该事件上的真实二矩支付，因为存活事件在当时的 $\mathcal H_t$ 可测。第 5 节使该费用超多项式小。由 (13)–(14) 对每个确定 $t\in J$ 取 $v=Y/|Y|$，并对低历史权使用 Jensen，亦有 $E_Q|Y_t|^2\lesssim_*1/R$，其中 $Q$ 若含未来信息可先把权对 $\mathcal L_t$ 条件化。对任意权用 (3)、(13) 和这一界给
$$
 E_Q[1_{\rm live}|d_t|^2]\lesssim_*1/R,\qquad d=z-m .
$$
取超界事件为权，如第 5 节，对预先任意大的 $A$，可在每个确定 $t\in J$ 取 $|d_t|^2\le C_A\ell^{C_A}/R$，例外 $O(e^{-A\ell^2})$。这里使用任意路径权尤为重要。按时间积分只需逐时一致的概率界。

接着由恒等式
$$
 N_m(H)=N_z(H)-N_z(m)+(A_z-A_m)(H-m)
$$
付真实高漂移余项。用 (1) 及 $\|\psi_m\|_4\le C$，有
$$
 |N_z(m)|\le C[(1+R^{1/4})|d|^2+|d|^3],\quad
 |(A_z-A_m)\xi|\le
 C\big[(|d|+|d|^2)|\xi|+|d|\|\psi_m\xi\|_2\big] .
$$
后式在势项中先配 $\psi_m\xi$，再对测试向量与 $d$ 用壳四范。以 (17) 的未条件化版本、$|d|$ 的逐时尾及第 3 节真实迹估计得
$$
 E_Q\int_\tau^T|\pi N_m|^2 dt
 \le E_Q\int_\tau^T|N_m(H)|^2dt\lesssim_*1/R .                 \tag{22}
$$
在例外上直接计真实 $N_m(H)$，用其多项式高阶矩并取 $A$ 充分大。

在 $[\tau,T]$ 上以 $W$ 加权后，原低历史 Itô 的鞅增量期望仍为零。对第 3 节 $Y$ 的方程用平方公式，把扩散能量移出。由 (1) 对任意两符号场和壳四范，
$$
 |\langle Y,f(M)-f(m)\rangle|
 \le C (|Y|^2+\|\psi_m Y\|_2^2+|Y|^4).
$$
事实上在同一 $\psi$ 处对主动系数的两个符号分别用 (1)，主动二次型的绝对值至多 $C(|Y|^2+\|\psi Y\|_2^2)$。对 $m,M$ 之间线段积分，$\|Y\|_4^4/R\le C |Y|^4$。由 (9)、(21)、(22) 和 $Y$ 的逐时二矩得
$$
 E_Q\int_\tau^T\|G-K_0\|_{\rm HS}^2dt\lesssim_* R.              \tag{23}
$$
具体地，平方公式右端只用末端 $E_Q|Y_T|^2$，起点负项可丢，四次积分在 (9) 好集以对数幂乘二次积分控制，余下用高阶矩。这里 $K_0$ 只依赖真实低历史。

## 8. 真实均值方向创新与条件剩余能量

令 $a=M_e m$，$M_e$ 为任意**固定**压缩。对低历史标量 $a^\top S a$ 用 Itô，$S$ 仅有有限变差。其漂移为
$$
 2a^\top A_m S a+2|a|^2-\tfrac12|K_0^\top a|^2+
 2a^\top S M_e\pi f+\tfrac1{2R^2}\|S^{1/2}M_eG\|_{\rm HS}^2 .
$$
由壳四范、$\|\psi_m\|_4\le C$ 得 $\|A_m\|_{\rm op}\le C\sqrt R$。势项测试两个壳向量的四范，主动项用 $\|D\psi_m\|_2$ 和两个壳四范。在真实 $\|\psi\|_4\le C$ 时可得 $|f(H)|\le C R^{3/4}$，其中三次项用 $\sqrt R\|\psi\|_4^3\|v\|_4$，主动项用 $\sqrt R\|D\psi\|_4^2|v|$。对 $\pi f$ 使用条件 Jensen 以及第 5 节对 $\|\psi\|_4$ 的尾即可。最后一项由真实迹估计可付。积分并使用 $|a|^2\le C R$，超出这些界时用真实多项式矩，得
$$
 E_Q\int_\tau^T|K_0^\top a|^2dt\lesssim_* R^{3/2}.
$$
合并 (23)，由于 $Q$ 的权在 $\tau$ 已知，得到
$$
 E\left[W\int_\tau^T R^{-2}|G^\top a|^2dt\right]\lesssim_* E W.
                                                               \tag{24}
$$
该式对任一 $\tau\in J$、$0\le W\le1$、$W\in\mathcal L_\tau$、$EW\ge e^{-A\ell^2}$ 有效，常数可依赖预设的 $A$，对 $\tau$ 一致。

令 $F_t=R^{-2}|G^\top a|^2$，$B_t=E[\int_t^T F_s ds\mid\mathcal L_t]$。这是可积鞅减去连续的有限变差过程，取右连续版本。令 $\sigma$ 是 $B$ 首次严格超过 (24) 中 $EW$ 系数的两倍或终点 $T$。取 $\tau=\sigma$ 和 $W=1_{\sigma<T}$，即知 $P(\sigma<T)<e^{-A\ell^2}$。右连续性保证提前退出时不低于阈值。停止后剩余条件能量为零，停止前至多 $B_t$。回到工程时间，末端平移为零，得第二个 D-B02 输出
$$
 \boxed{\sup_\tau\left\|E_\tau\int_{\tau}^{0}1_{t<\sigma}
        e^{2\kappa t}|m^\top M_e^\top G|^2dt\right\|_\infty
        \lesssim_*1.}                                          \tag{25}
$$
这里 $\kappa\asymp R^2$。若工程记忆窗超过 $J$，从终点向前分成等长为 $|J|/R^2$ 的末段窗，只有最早一段可短，每段向前另取相同烧入，在首个坏窗的退出处停止全部后续项。较早整段按条件塔式及 $e^{2\kappa t}$ 作几何求和。对固定工程总时长，窗口数至多多项式，坏集仍可取任意预设 $A$ 的尾。

于是沿用 [gain.md 第 5 节](../../TIRG_Phase03_Agent3_Current/critical/gain.md) 的低历史鞅括号与指数尾证明，对同一物理臂两部电影，
$$
 E\int e^{\kappa t}|m^\top M_e^\top G|\,|G_Q|dt
 \lesssim_* p_B J_B+O(R^{-\infty}).                             \tag{26}
$$
先得 $q\log(e/q)$，其中 $q=E|U W_{\rm film}|\le C p_BJ_B$，在 $q<e^{-\ell^2}$ 时直接计超多项式小项。去停用 $E\int|G_Q|^2\le2E|U W_{\rm film}|^2$ 及 $m,G$ 的多项式高阶矩。合并此前的中心增益即得完整工程二次创新同价，物理量再除 $R$。式 (25)–(26) 没有使用随时变化的任意测试矩阵，(15)–(16) 则允许在该时刻依低历史选定方向。两者都没有给出宽高域、跨历史条件均值、临界质量窗本身或非零下界。

### 已知低场与原壳的交叉项

固定的低到高压缩 $B$ 也可直接处理。对 $a=BL$，(15) 与径向尾给出 $E[u^2 a^\top\Sigma a]\lesssim_* E|U|^2+O(R^{-\infty})$。对增益重做本节 $a^\top S a$ 的计算，$da=B\pi g\,dt+\sqrt2 B\,dI^0/R$，噪声项为 $2\operatorname{tr}(SBB^\top)/R^2=O(1)$。低块没有薄壳四范，但在真实 $\|\psi\|_4\le C$ 时对整个球用带限 Bernstein，
$$
 |g(H)|\le C\sqrt R(1+\|\psi\|_6^3+\|D\psi\|_4^2)
   \le C R^{5/4}.
$$
所以 $a^\top S B\pi g$ 的费用至多 $O(R^{7/4})$ 加原来的尾，仍小于 $R^2$。结合 (23) 即得 (24)–(26) 对 $a=BL$ 的版本。真实 $L^\top B^\top H$ 的低历史预测为 $L^\top B^\top m$，在工程时间按 $dI^0/\sqrt2$ 归一的增益还含 $2B^\top m$。由 $|m|^2\le CR$ 及指数尾，另在该条件退出时停止，该项在 (25) 左端只增 $O(R^{-1})$ 的平方能量，去停同上。由此也覆盖同一收缩壳上的固定移频低高交叉项。这里的已知低场始终指完整分析历史，不能替代仅由有噪电影读数决定的后验。

## 9. 复核

同目录运行 `python3 -B check.py`，仅依赖 NumPy。脚本在 256 组非对易实矩阵中独立展开 (6)、(12) 的线性部分、(18) 和单矩阵加权恒等式，并复算不同次数的 Chebyshev 外推误差。输出见 [check.txt](check.txt)。这些小维测试用于核对系数和符号，渐近界由上述证明给出。
