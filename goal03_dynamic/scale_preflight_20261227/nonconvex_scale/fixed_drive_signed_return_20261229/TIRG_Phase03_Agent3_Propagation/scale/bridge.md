# 固定驱动下直接用真实电影的条件场控制 KL 尾

**新结论。** 对任意白化增益，原始正片和倒片的负对数似然平方根之差，单侧受控于真实稳态流在正片条件分布下对**一个梯度**的配对。这个梯度来自倒片的未来读数似然。取所有梯度的上确界也成立，后一版本连倒片的消息都不需要。在原物理参数包络内，显式参考二形式中接触固定个数 Fourier 腿的全部项、全谱径向近对角带和空间场幅不超过给定阈值的全谱部分，均能按对数成本支付。第 6 节还给出完全使用正向物理半群的时间导数判据。原来两侧 Brownian 增量估计中的 $\sqrt h\|D_C\|$ 消失。

还须控制真实剩余流。下文给出只涉及原电影所达配对的充分条件，没有把试探二形式当作真实流的原函数。没有证明物理临界轨道、两相机信号比或完整临界 KL 同幂。

## 1　真实桥与两个似然

使用工程时间，正臂扩散为 $dX=b\,dt+\sqrt2\,dW$，平稳密度为 $\rho$，记
$$
 v=b-\nabla\log\rho,\qquad b^*=b-2v,\qquad \operatorname{div}(\rho v)=0 .
$$
倒臂是从同一稳态出发的 $b^*$。每次固定物理驱动符号。$t_j=jh$，$j=0,\ldots,4$，$h=.004$，$T=4h$。$D_C$ 为某个原相机的白化读出，允许随盒改变。记
$$
 f_j(x)=\exp(-|y_j-D_Cx|^2/2),\qquad f=\prod_j f_j(X_{t_j}),
 \qquad S_\pm=-\log E_\pm f .
$$
两臂用同一顺序的 $y$。$p=c e^{-S_+}$、$q=c e^{-S_-}$，$c=(2\pi)^{-d/2}$，$d$ 为整片实维数。$q$ 恰为 $p$ 的帧反序。

对每个 $y$ 在正臂上取真条件路径律 $Q_y=e^{S_+} f P_+$，时刻密度 $\sigma_t$。开帧间隙内，$G_t$ 与 $F_t$ 分别为正臂给定 $X_t=x$ 后未来与过去因子乘积的条件期望。记
$$
 u=\nabla\log G_t,\qquad a=\nabla\log F_t,\qquad
 d_t=\nabla\log(\sigma_t/\rho)=u+a .
$$
最后一式由 $\sigma_t=e^{S_+}\rho F_tG_t$ 得到。定义
$$
 \langle B,C\rangle_y=\int_0^T\int B(t,x)\cdot C(t,x)\,\sigma_t(x)\,dx\,dt,
 \qquad \|B\|_y^2=\langle B,B\rangle_y.
$$
正向条件漂移为 $b+2u$，逆时间条件漂移为 $b^*+2a$。有
$$
 S_+=D(\sigma_0\|\rho)+E_{Q_y}[-\log f]+\|u\|_y^2
 =D(\sigma_T\|\rho)+E_{Q_y}[-\log f]+\|a\|_y^2,
 \qquad \|d_t\|_y^2\le4 S_+.                                    \tag{1}
$$
这里 $\|d_t\|_y$ 包含时间积分。

证明用正向密度鞅 $M_t=E_+[e^{S_+}f\mid\mathcal F_t]$。已到时刻的因子乘以未来消息再乘常数就是 $M_t$，在曝光处连续。分段 Itô 给 $dM_t=\sqrt2 M_t u\cdot dW_t$，且 $0<M_t\le e^{S_+}$。应用 $x\log x$ 得能量等式，先在远离零处停止，再用有界收敛和单调收敛。逆向同理。这一证明也给出稍后需要的高阶控制
$$
 A_u=\int_0^T |u(t,X_t)|^2dt,\qquad
 E_{Q_y}e^{A_u/4}\le e^{S_+/2},\qquad E_{Q_y}e^{A_a/4}\le e^{S_+/2}.       \tag{2}
$$
事实上 $Q_y$ 下 $\log(M_T/M_0)=\sqrt2\int u\cdot dW^y+A_u$。故 $(M_T/M_0)^{-1/2}e^{A_u/4}$ 是从 1 出发的非负局部鞅的终值，初始条件期望至多 1。再用 $M_T\le e^{S_+}$ 和 $E_{Q_y}M_0^{-1/2}=E_+ M_0^{1/2}\le1$。逆向重复即可。特别对任意固定 $k\ge1$，$A_u,A_a$ 在 $Q_y$ 下的 $L^k$ 范数至多 $C_k(1+S_+)$，将指数尾从 $2 S_+$ 起积分即得。

## 2　单侧梯度比较

令 $f_j^\epsilon=\epsilon+(1-\epsilon)f_j$，$0<\epsilon<1$，$f^\epsilon$ 为乘积。倒臂同顺序读数的未来消息记 $G_t^{-,\epsilon}$，定义
$$
 z_\epsilon=\nabla\log G_t^{-,\epsilon},\quad
 S_-^\epsilon=-\log E_- f^\epsilon,\quad
 \sigma_{0,\epsilon}^-=\operatorname{Law}_{e^{S_-^\epsilon}f^\epsilon P_-}(X_0).
$$
所有配对仍按正臂条件律。精确恒等式为
$$
 S_-^\epsilon-S_+
 =2\langle v,z_\epsilon\rangle_y-\|z_\epsilon-u\|_y^2
 -D(\sigma_0\|\sigma_{0,\epsilon}^-)
 +E_{Q_y}\log(f/f^\epsilon).                                     \tag{3}
$$
证明在 $Q_y$ 下跟踪倒臂的归一化密度消息
$e^{S_-^\epsilon}\prod_{t_j\le t}f_j^\epsilon(X_{t_j})G_t^{-,\epsilon}(X_t)$
的对数。其漂移为 $2(v+u)\cdot z_\epsilon-|z_\epsilon|^2$，曝光时没有跳跃。终值期望为 $S_-^\epsilon+E_{Q_y}\log f^\epsilon$，初值期望为 $D(\sigma_0\|\rho)-D(\sigma_0\|\sigma_{0,\epsilon}^-)$。用 (1) 即得 (3)。

这些计算只需有限盒。正反消息在开间隙内局部光滑，倒臂正则化消息下界为 $\epsilon^5$。其归一化密度鞅在倒臂下有正下界和有限上界，用二次变差等式得 $\int_0^T E_\rho |z_\epsilon|^2 dt<\infty$，再用 $\sigma_t\le e^{S_+}\rho$。实际 $v\in L^2(\rho)$ 可由稳态方程对 $\log\rho$ 的截断测试得到。具体地，测试 $\chi_n^2\log\rho$，$\chi_n$ 为半径 $n$ 内为一、$2n$ 外为零、梯度 $O(1/n)$ 的截断，分部积分后用 Young 吸收一半 Fisher 项，剩下由 $E_\rho[|b|^2+(\log\rho)^2]$ 控制。该矩由有限盒四次尾及稳态对数夹界给出。于是 (3) 的随机积分可取期望，无须假定倒臂切向流矩界。

对任何流 $r$ 定义
$$
 \Lambda_y(r)=\liminf_{\epsilon\downarrow0}
 \frac{\langle r,z_\epsilon\rangle_{y,+}}{\|z_\epsilon\|_y},
 \qquad \langle r,z\rangle_{y,+}=\max(0,\langle r,z\rangle_y)
$$
（沿 $\epsilon=1/n$ 即可，零分母取零）。由 (3) 丢掉最后两项，记当次比为 $\lambda$，$s=\|z_\epsilon\|_y$，右侧至多
$2\lambda s-(s-\|u\|_y)^2\le 2\lambda\sqrt{S_+}+\lambda^2$。令 $\epsilon\downarrow0$ 得
$$
 \boxed{\sqrt{S_-}\le\sqrt{S_+}+\Lambda_y(v).}                     \tag{4}
$$
也可用较大的 $\|\operatorname{div}_{\sigma}v\|_{-1,\sigma}$ 代替 $\Lambda_y(v)$，这里负一范数定义为在 $\|\nabla\varphi\|_y\le1$ 的光滑时空测试上取 $|\langle v,\nabla\varphi\rangle_y|$ 的上确界，仅求空间梯度。对正则化消息作空间截断、避开有限个曝光时刻再逼近即可。此版本只需正臂真实条件边际。

若取任意光滑反对称矩阵 $N$ 并精确分解
$$
 v=\delta_\rho N+r,\qquad
 (\delta_\rho N)_i=-\rho^{-1}\sum_j\partial_j(\rho N_{ji}),
$$
则
$$
 \langle\delta_\rho N,z_\epsilon\rangle_y
 =\int_0^T E_{\sigma_t}[d_t^\top N z_\epsilon]\,dt,\qquad
 \Lambda_y(v)\le\|N^\top d_t\|_y+\Lambda_y(r).                  \tag{5}
$$
这是按真实 $\sigma_t$ 分部积分，二阶对称偏导与反对称 $N$ 缩并严格为零。充分的可积条件为 $N,\delta_\rho N,N^\top d_t$ 分别在相应 $L^2$，此时可先乘空间截断再取极限。以下线性试探矩阵与光滑截断后的矩阵满足这些条件，带多项式权的稳态 Fisher 矩可用上述测试再乘多项式权得到。

式 (5) 表明即使选取全部梯度作测试，若真实原函数满足 $\sup_x\|N(x)\|_{\rm op}\le K$，也只有 $S_-\le(1+2K)^2 S_+$。这个例子说明所得常数对扇形界仅二次增长。下文不假设全局扇形界。

## 3　转成原来需要的幂次估计

记 $L=S_--S_+$，$w=\tanh(L/2)$，$H=E_p w^2$，$I=D(p\|q)$，$M=E_+\sum_j|D_C X_{t_j}|^2$。若 $H=0$ 则 $I=0$。否则令 $B_H=1+\log((1+M)/H)$。任意固定 $k\ge1$ 均有
$$
 E_p[w^2(1+S_+)^k]\le C_{d,k}H B_H^k.                           \tag{6}
$$
取 $0<\alpha<2/(d+2)$，用权 $1+|y|^2$ 作 Hölder 估计，
$$
 E_p e^{\alpha S_+}=c^\alpha\int p^{1-\alpha}
 \le c^\alpha(1+M+d)^{1-\alpha}
 \left[\int(1+|y|^2)^{-(1-\alpha)/\alpha}\,dy\right]^\alpha .
$$
对概率密度 $w^2p/H$ 使用此指数尾与平凡概率上界 1 的较小者并积分即得 (6)。

反序交换 $p,q$。按混合律 $m=(p+q)/2$，$I=E_m wL\ge2H$，且 $0\le I-E_p w^2L=E_m(1-w^2)wL\le2H$。故
$$
 \boxed{2H\le I\le 2H+2\sqrt{C_d H B_H\,J}+J,\qquad
 J=E_p[w^2\Lambda_y(v)^2].}                                      \tag{7}
$$
这是充分条件。由于 (3) 中存在负项，不能倒过来把 $J$ 的小量宣称为必要条件。也可以只在 $L>1$ 定价，因为 $I=E_p[L(1-e^{-L})1_{L>0}]$，在 $0<L\le1$ 的贡献为 $O(H)$，在 $L>1$ 有 $w^2\ge\tanh^2(1/2)$。

## 4　原 M1 物理包络下能无条件支付的二形式

照前文 TIRG_Phase03_Agent3_FixedGap/rate/volume.md 第 1–2 节，用单位体积实正交基，$K_k=9|k|^2$，锐球 $|k|\le R$，场为 $\phi$，$Z=|X|^2=\|\phi\|_2^2$。假设
$$
 u_R\asymp R,\quad |r_R|\le CR^2,\quad |g_R|\le C R^{-1/2},
 \quad |H_0|\le CR^{5/2},\quad R\ge3 .
$$
这包括 $u_R=R/3,\ g_R=\pm .02\sqrt{3/R},\ H_0=0$ 及包络内任意质量。它不把临界质量与 $R$ 校准。定义
$$
 A=\tfrac12 X^\top(K+r_R)X+\tfrac{u_R}{24}\int\phi^4-H_0 X_0+C_0R^3
 \asymp R^3+R\|\phi\|_4^4 .
$$
已有 $E_\rho e^{A/2}\le e^{CR^3}$ 和 $\mathcal L e^{A/2}\le CR^5 e^{A/2}$，来自四次漂移对主动项的吸收。把 $[0,T]$ 切成长度至多 $R^{-2}$ 的片段，在每段用非负超鞅 $e^{-CR^5 s}e^{A/2}$ 的最大不等式并用平稳性，得到
$$
 P_+\{\sup_{[0,T]} A>z\}\le (1+TR^2)e^{CR^3-z/2}.
$$
在 $Q_y$ 下右侧再乘 $e^{S_+}$ 即可。因此
$$
 \left\|\sup_{[0,T]}\frac ZR\right\|_{L^2(Q_y)}
 \le C\left(1+\sqrt{S_+/R^3}\right),                             \tag{8}
$$
因为 $Z^2\le\|\phi\|_4^4\le C A/R$。同式也适用于 $\|\phi\|_4^2/R$。

写出上游 ACTUAL_KL_TAIL_HODGE_ROW_MARTINGALE_ZH.md 的显式试探二形式，取参考精度 $a_k=K_k+1$，
$$
 \mathcal M_{ki}=-2g_R\frac{K_i-K_k}{a_i+a_k+a_{-k-i}}X_{-k-i}
$$
仅保留原锐球三腿。使用复 Fourier 基书写双线性型，转回实正交基保持算子范和 Hilbert–Schmidt 范。下列两个区域的并集定义 $N$，其余置零。掩码按交换及同时变号对称。

* 至少一腿在预选的 $m$ 个 Fourier 指标中，包括原相机全部腿。每行或每列平方和至多 $4g_R^2 Z$，所以这部分算子范平方至多 $8m g_R^2 Z$。
* 在剩余区域内，$\big||k|-|i|\big|\le1$。对固定 $k$，这样的 $i$ 至多 $C(1+|k|)^2$ 个，可用单位立方体覆盖球壳。标量分式绝对值至多 $C/(1+|k|)$。故 Cauchy 给每行绝对和至多 $C|g_R|\sqrt Z$，每列亦然，Schur 界给算子范平方至多 $C g_R^2 Z$。该带覆盖整个锐球的所有相邻半径。若宽度变为 $b\ge1$，同法得到平方代价 $Cb^3 g_R^2 Z$，小半径 $|k|\le2b$ 直接用 $O(b^3)$ 点和分式上界 1。

所以 $\|N\|_{\rm op}^2\le C(m+1)Z/R$。在条件路径上先取 $Z/R$ 的时间上确界，再对 $\int |d_t|^2dt\le2(A_u+A_a)$ 用 (2)、(8) 及 Cauchy，得到
$$
 \|N^\top d_t\|_y^2
 \le C(m+1)(1+S_+)(1+\sqrt{S_+/R^3}).
$$
记 $r=v-\delta_\rho N$。由 (5)–(7)，
$$
 \boxed{
 I\le C_d (m+1)H\big(B_H+R^{-3/2}B_H^{3/2}\big)
       +C E_p[w^2\Lambda_y(r)^2].}                              \tag{9}
$$
因此真实试探部分在 KL 上界中只有对数成本，即使白化矩阵按正幂增长。剩余流中包括全部未入选的试探项和真实主动稳态分数修正，不能忽略其中任何一项。这里并未借用被动高斯场定价。

设独立标度 $s\to\infty$，$M,R\le s^{O(1)}$，$m=s^{o(1)}$，目标 $\tau\in[s^{-O(1)},1]$。若 $H\le\tau s^{o(1)}$ 且 $E_p[w^2\Lambda_y(r)^2]\le\tau s^{o(1)}$，则 $I\le\tau s^{o(1)}$。即使 $H$ 超多项式小也成立，因为 $x(1+\log((1+M)/x))^k$ 在 $x$ 足够小时递增。充分条件还可用 $\Lambda_y(r)$ 在 $p$ 下每个固定有限阶范数为次幂代替，按 Hölder 后取任意大固定阶。若另有 $H=\tau s^{o(1)}$，则 $I$ 同幂。$s$ 可用 $R$，或已独立校准的 $\xi$。

## 5　进一步覆盖全部非对角指标，仅留下大场部分

式 (9) 并非只能选稀疏指标。可对整张试探矩阵先作物理空间截断，给出另一条不需要归一化静态高矩的结论。

把 $\mathcal M[\psi]$ 定义为第 4 节的双线性矩阵公式，其中用任意实周期函数 $\psi$ 的系数 $\widehat\psi_{-k-i}$。两条测试腿 $k,i$ 仍限在原锐球。第三腿此处可至 $2R$，仍用 $K_k=9|k|^2$。当 $\psi=\phi$ 时第三腿自动为原锐球，**总和严格保留原硬截断**。这一步只用于线性拆分。若先把截断后的 $\psi$ 锐投影再估计无穷范数，则不能沿用下面的论证。

令 $P_\ell=e^{-\ell K}$ 为整个环面热半群，$A,B$ 为原锐球中的实测试场。由分母的 Laplace 表示，
$$
 \mathcal M[\psi](A,B)
 =-2g_R\int_0^\infty e^{-3\ell}\int
 (P_\ell\psi)\left[(P_\ell A)(KP_\ell B)-(KP_\ell A)(P_\ell B)\right]
 \,dx\,d\ell.                                                    \tag{10}
$$
内积分为空间积分。这里可以完全消掉按热时间逐段求和得到的 $\log R$。令 $\Psi=P_\ell\psi$、$A_\ell=P_\ell A$、$B_\ell=P_\ell B$，用 $K=-\Delta_{\rm sp}$ 的空间导数约定。空间分部积分后方括号与 $\Psi$ 的积分等于
$$
 \int\nabla_{\rm sp}\Psi\cdot(A_\ell\nabla_{\rm sp}B_\ell-B_\ell\nabla_{\rm sp}A_\ell).
$$
设 $X_\ell^2=\int A_\ell^2|\nabla_{\rm sp}\Psi|^2$，
$Y_\ell^2=\int \Psi^2|\nabla_{\rm sp}A_\ell|^2$。同时运用两个热方程得
$$
 \frac{d}{d\ell}\int\Psi^2 A_\ell^2
 \le -2 X_\ell^2-2Y_\ell^2+8X_\ell Y_\ell
 \le -X_\ell^2+14Y_\ell^2 .
$$
由无穷范收缩和 $\int_0^\infty\|\nabla_{\rm sp}A_\ell\|_2^2\,d\ell\le\|A\|_2^2/2$，
$\int_0^\infty X_\ell^2d\ell\le 8\|\psi\|_\infty^2\|A\|_2^2$。
与 $B_\ell$ 的梯度能量作 Cauchy，再交换两腿，得到全谱界
$$
 \|\mathcal M[\psi]\|_{\rm op}\le 8 |g_R|\|\psi\|_\infty.          \tag{11}
$$
还有无条件全谱界
$$
 \|\mathcal M[\phi]\|_{\rm op}
 \le C |g_R|R^{3/4}\|\phi\|_4 .                                  \tag{12}
$$
确实对不带 $K$ 的测试腿在空间取四范，带 $K$ 的用 $\|KP_\ell\|_{2\to2}\le C\min(R^2,\ell^{-1})$，$\phi$ 取四范。由 Fourier 和的 Cauchy 界及二范插值，
$\|P_\ell\|_{2\to4}\le C\min(R^{3/4},1+\ell^{-3/8})$。在 $\ell=R^{-2}$ 处分开积分即得 (12)。故选整张试探矩阵时，式 (9) 中 $m+1$ 可换成 $R^{3/2}$，比逐行累加的 $R^3$ 小，但仍非次幂。

更有效的是对任意 $L_0\ge1$ 选光滑截断 $\chi$，在 $[-1,1]$ 为恒等、在 $[-2,2]$ 外为零且 $|\chi(s)|\le |s|$。设
$$
 \phi_c=L_0\sqrt R\,\chi\left(\phi/(L_0\sqrt R)\right),
 \qquad \phi_e=\phi-\phi_c .
$$
由 (11)，$\|\mathcal M[\phi_c]\|_{\rm op}\le C L_0$，与状态无关。剩余项仅在 $|\phi|>L_0\sqrt R$ 的空间点有源。令
$$
 r_*=v-\delta_\rho\mathcal M[\phi],
 \qquad
 r_e=r_*+\delta_\rho\mathcal M[\phi_e].
$$
由 (1)、(5)、(7)，
$$
 I\le C_d H B_H\{1+L_0^2\}+C E_p[w^2\Lambda_y(r_e)^2].        \tag{13}
$$
即使截断函数依赖状态，二形式分部积分也精确包含了它的导数。按 (5)，定价 $r_e$ 时只需将
$\langle r_*,z_\epsilon\rangle_y+\int E_{\sigma_t}\mathcal M[\phi_e](d_t,z_\epsilon)\,dt$
作为一个有号量使用，后项可直接用 (10)。因此在所有非对角指标上，额外困难只发生于物理场超过给定阈值的空间部分。

还可同时纳入第 4 节的选区。令 $\Pi$ 表示所选两腿和径向带的逐项掩码，用
$$
 N=\mathcal M[\phi_c]+\Pi\mathcal M[\phi_e],
 \qquad r=r_*+\delta_\rho(1-\Pi)\mathcal M[\phi_e] .
$$
每列每行的系数向量二范仍至多 $2|g_R|\|\phi_e\|_2$，且
$\|\phi_e\|_2^2\le 4\|\phi\|_4^4/(R L_0^2)$。由第 4 节及 (8) 证明中的最大值尾，
$$
 \boxed{
 I\le C_d H\left[(1+L_0^2)B_H+
 \frac{m+b^3}{L_0^2}\left(B_H+\frac{B_H^2}{R^3}\right)\right]
 +C E_p[w^2\Lambda_y(r)^2].}                                   \tag{14}
$$
此处带宽 $b\ge1$。具体地，$\sup_t\|\phi_t\|_4^4/R^2$ 在 $Q_y$ 下二范至多 $C(1+S_+/R^3)$，以此代替 (8)，其余相同。$\phi_e$ 的额外 Fourier 腿在 $N$ 与剩余项中严格抵消，未替换动力学或相机。取 $L_0,m,b$ 至多次幂时，(14) 的首项可全部按次幂支付。

另一个可检验的条件直接用整张二形式，考察条件梯度在物理空间是否集中。由 (10) 在空间取 $4,4,2$ 三个指数，
$$
 |\mathcal M[\phi](A,B)|
 \le C|g_R|(1+\log R)\|\phi\|_4
 \min(\|A\|_4\|B\|_2,\|A\|_2\|B\|_4).
$$
这里用到 $\|KP_\ell A\|_4\le C\min(R^2,\ell^{-1})\|A\|_4$。第二项来自对环面热核用周期化高斯的二阶导数一范界。第一项来自取锐球外平滑延拓、在锐球内等于 $K/R^2$ 的缩放紧支乘子，其卷积核一范由固定光滑函数逆 Fourier 变换的一范控制，再用热收缩。没有用锐球投影的四范有界性。

把 $d_t$ 视为实正交基展开的空间场，令
$$
 U_y=\left(E_{Q_y}\left[\left(\int_0^T\|d_t(X_t)\|_{L^4_{\rm sp}}^2dt\right)^2\right]\right)^{1/2}.
$$
用 (8) 后的四范版与 Cauchy 即得
$$
 \|\mathcal M[\phi]^\top d_t\|_y^2
 \le C(1+\log R)^2(1+\sqrt{S_+/R^3})\, U_y .
$$
因此如果该右侧以 $w^2p$ 积分后至多 $\tau s^{o(1)}$，则 (9) 的剩余流可直接只留 $r_*$。这是对真实桥空间分布的充分条件。式 (2) 已无条件控制把四范换成二范的版本，二者之间的增益还需证明。

## 6　只用正向物理半群的时间导数版本

以下独立估计可以绕开真实稳态分数和全部二形式。用相同的物理正向扩散，按倒序数据 $y_4,\ldots,y_0$ 构造第 2 节的正则化未来消息。在时间 $T-t$ 取它的对数，记作 $B_t^\epsilon(x)$。定义
$$
 \mathcal V_y=\liminf_{\epsilon\downarrow0}
 \frac{[-\int_0^T\int (\partial_t\sigma_t)B_t^\epsilon\,dx\,dt]_+}
 {\|\nabla B^\epsilon\|_y}.
$$
分母为零时商取零。导数只在开间隙取，按空间弱形式解释。这一项只检测真实正片条件边际的**时间变化**，测试函数全用原正向半群。记 $D_j=D(\sigma_{t_j}\|\rho)$，则
$$
 \boxed{
 S_-\le S_+ +D_4-D_0+2\|u\|_y\,\mathcal V_y+\mathcal V_y^2
 \le 2S_+ +2\sqrt{S_+}\mathcal V_y+\mathcal V_y^2.}                \tag{15}
$$

证明将真实条件路径 $Q_y$ 按时间倒置。这条路径在倒置的时钟下漂移为 $b^*+2a$，与上述正向消息对应的漂移 $b$ 相差 $2(a-v)$。同 (3) 的计算，丢去初始负相对熵和正则化负项后，
$$
 S_-^\epsilon
 \le D_4+E_{Q_y}[-\log f]+2\langle a-v,\nabla B^\epsilon\rangle_y
 -\|\nabla B^\epsilon\|_y^2 .
$$
另一方面，正片条件路径的 Fokker–Planck 方程给出
$$
 \partial_t\sigma_t=-\operatorname{div}(\sigma_t(v+u-a)).
$$
因此
$\langle a-v,\nabla B^\epsilon\rangle_y
=\langle u,\nabla B^\epsilon\rangle_y-\int_0^T\int (\partial_t\sigma_t)B_t^\epsilon$。
把右侧代回，对梯度范数最大化并用 (1)，即得 (15)。这项时间变化可直接由物理正向路径量
$\int\psi\,\sigma_t=E_+[f\psi(X_t)]/E_+f$
对固定测试 $\psi$ 的弱导数求出，无需先算 $b^*$。配对里的导数不作用在 $B_t^\epsilon$ 上。

故在 (9) 的同一有限幂目标下，也可以独立检查
$$
 E_p[w^2\mathcal V_y^2]\le \tau s^{o(1)} .
$$
较强但不需要测试具体消息的替代量为
$\mathcal K_y=\sup_{\|\nabla\psi\|_y\le1}
|\int_0^T\int(\partial_t\sigma_t)\psi|$。
若 $\mathcal D_y$ 是 (4) 后的全梯度负一范数，则
$|\mathcal K_y-\mathcal D_y|\le\|u-a\|_y\le2\sqrt{S_+}$。
因此两种全梯度条件在幂次目标上等价。单梯度版本分别测试不同的消息，保留了有号相消。时间导数版没有假定真实条件边际的速度一定小。

## 7　核验与边界

同目录 check_bridge.py 在二维带旋转的线性扩散上对高斯后验作确定性积分，逐项核验 (1)、(3) 在无正则化时的恒等式、(4)、(5)、(15) 与条件边际的时间导数。另用三维锐球的试探系数检查截断拆分、(10) 与行界。这里使用网格截断值的三角插值来验证矩阵代数，不对连续截断场作误差认证。线性扩散只用于检查符号与常数。核验没有产生原 M1 的临界数据。

沿二形式这条路线，完整物理结论仍取决于 (14) 最后一项。它只要求真实分数修正与大场余项在同一个倒臂梯度上的正向配对，允许两者抵消。已付部分无需倒臂的切向流、全场混合时间、白化增益次幂或归一化静态高阶矩。若用所有梯度的上确界替换单一梯度，证明可完全避开倒臂计算，但会损失这种针对具体读数的选择性。
