# 两条隐藏腿的平方下界与原 B 单帧判据

本节补充 TIRG Phase 03 的 angular 式 (4)、(7)、(12) 和 (13)。保留连续主动稳态、固定非零物理驱动、原锐球和原五帧。主要结论是式 (2)、(6) 及 (10)。即使不知道和动量腿的临界幂，在一个只由 B 三模界定的区域内，和腿也无法令指定反馈组翻号。文末给出整组的充分条件。

严格限制结论的对象。下文的 $\mathcal B_T$ 是 angular 原分解中的两项，依赖内部插值。**全文没有由该组正号推出完整反序差 $F(T)$ 的正号、下界或方向信息指数。** 没有改动插值、相机或端点观测。

## 1　六阶项含有原 B 能测出的两个相位分量之一

令 $R\ge4$，$b=(1,1,0),c=(1,2,0),d=b+c,e=c-b$，$S_i=|X_i|^2$，$P_i=E S_i$，$W=S_b+S_c,D=S_b-S_c,H=S_d+S_e$，$a=\pm .02\sqrt{3/R}$。原 B 交换第一、第二空间轴后恰为 $(e,b,c)$。这里 $d$ 是和动量，区别于其他文档用作 B 第三腿的 $(2,1,0)$。

沿用实向量 $x_i=\sqrt2(\Re X_i,\Im X_i)$。$M_j$ 的非对角块及其转置分别由 $T_d v=X_d\bar v,T_e v=\bar X_e v$ 给出。设
$$
 y=(M_d+M_e)x,\quad G=|y|^2,\quad N=117M_d+9M_e,\quad K=y^\top Ny,
 \quad Z_d=X_b X_c\bar X_d,\quad Z_e=X_b X_e\bar X_c,
 \quad Z=\Re(Z_d+Z_e),\quad I_i=\Im Z_i\quad(i=d,e).
$$
令 $V_z=W+4zZ+z^2G$，$\mathcal T_z=V_z G+D(|y_b|^2-|y_c|^2)$，$J_z=\mathcal T_z+2z DK/27$。对任一原时距 $T=nh$，用原插值 $z=z(t)$，$|z|\le |a|$，中间半窗等于 $a$，两端等于零。取 $\ell>0$，$p_t=P_{T-t}(W+\ell), q_t=P_t^\dagger(W+\ell)$ 为真实正反预测。指定组是
$$
 \mathcal B_T(\ell)=\frac{27}2\int_0^T E\left[\frac{p_t q_t}{(\ell+V_z)^2}z^2 J_z\right]dt .
 \tag{1}
$$

逐场有
$$
 \boxed{\mathcal T_0=8(Z^2+I_d^2+I_e^2),\qquad
 \mathcal T_z=(zG+2Z)^2+4Z^2+8 I_d^2+8 I_e^2.} \tag{2}
$$
证明可将 $b,c$ 两个振幅调成实非负数 $r,s$，其余振幅同步按空间平移变换。令 $u=X_d,v=X_e$ 表示调相后的值。此时 $y_b,y_c$ 的复数形式分别为 $\sqrt2 s(u+\bar v),\sqrt2 r(u+v)$。将其代入 $\mathcal T_0=2 S_b|y_b|^2+2 S_c|y_c|^2$ 即得。所有量对平移不变，零振幅按连续性处理。这说明两个实部可以互相抵消，两个虚部的平方各自保留。

设真实增益还原读数为 $Y_i=X_i+\eta_i$，独立圆复高斯噪声 $E|\eta_i|^2=\nu_i$。由条件期望
$$
 M_e:=E I_e^2=\tfrac12 E\left[\prod_{i=b,c,e}(|Y_i|^2-\nu_i)-\Re (Y_bY_e\bar Y_c)^2\right],
 \qquad Q_0=E\mathcal T_0\ge 8 M_e.\tag{3}
$$
式 (3) 完全使用原 B 单帧，不用 $d$ 的观测。虚部均值可因共轭对称为零，其二矩仍有信息。式中取复数的平方再取实部。

## 2　对任意隐藏和腿的一致下界

定义
$$
 \delta=|D|/W,\quad v=|a|\sqrt{S_e},\quad A=26/(3\sqrt2),\quad B=28/3,\quad
 k=B\delta v-\frac5{24}(1-\delta),\quad
 \psi(\delta,v)=\max_{w\ge0} w^2(k+A\delta w-w^2/4).
$$
$W=0$ 时以零定义 $\delta$。当 $k+A^2\delta^2\le0$ 时 $\psi=0$，否则代入
$w=(3A\delta+\sqrt{9A^2\delta^2+8k})/2$ 即得最大值。记
$$
 \mathcal G=\{(338/9)\delta^2+(28/3)\delta v\le (5/24)(1-\delta)\},
 \qquad \mathcal C=\{\delta\le1/16,\ v\le1/12\}\subset\mathcal G.
$$
矩形右上角恰为等号。以下两个界同时成立，
$$
 \boxed{z^2J_z\ge z^2\mathcal T_0/8-W^2\psi(\delta,v),\quad
 J_z\ge\mathcal T_0/8\ge I_e^2\qquad\text{在 }\mathcal G\text{ 上}.} \tag{4}
$$

证明如下。由第一节调相式及反三角不等式，$G\ge 2W(|X_d|-|X_e|)^2$。从而
$$
 \|N\|\le 117\sqrt{G/(2W)}+126\sqrt{S_e},\qquad |K|\le\|N\| G .
$$
又 $\mathcal T_0\ge(1-\delta)WG$，用 $8Z^2\le\mathcal T_0$ 和 $4|zZG|\le (2/3)\mathcal T_0+(3/4)z^2G^2$，得 $\mathcal T_z\ge\mathcal T_0/3+z^2G^2/4$。置 $w=|z|\sqrt{G/W}$，则
$$
 J_z-\mathcal T_0/8 \ge WG\,(w^2/4-A\delta w-k).
 \tag{5}
$$
配方后括号至少为 $(w/2-A\delta)^2$ 于 $\mathcal G$，一般情形乘 $z^2$ 再对 $w$ 取最小即得 (4)。整个推导允许 $G=0$。

**把分母也计入。** 在 $\mathcal C$ 上，逐点有
$$
 \boxed{\frac{p_t q_t z^2 J_z}{(\ell+V_z)^2}\ge
 z^2 I_e^2\left(\frac{\ell}{\ell+4W}\right)^2 .} \tag{6}
$$
由 $4Z=x^\top y$ 得 $V_z\le W(1+w)^2$，且 $p_t,q_t\ge\ell$。若 $w\le1$ 直接用 (4)。若 $w\ge1$，则 $A\delta\le2/5$，由 (5) 得 $z^2 J_z\ge W^2 w^4/100$，同时 $z^2 I_e^2\le v^2 S_b S_c\le W^2/576$。最后 $\ell+V_z\le (\ell+4W)w^2$ 即得。这给原插值中限定在 $\mathcal C$ 上的子积分严格正的下界，因为有限盒真实稳态密度处处正，且 $I_e$ 在该开集内部不恒零。它未控制补集。

## 3　原有限帧距整组的单帧充分判据

记 $Q_X(s)$ 为随机变量 $X$ 的升序分位数，$0<s<1$。令
$$
 C_\ell=E\left[\mathbf1_{\mathcal C} I_e^2\left(\frac{\ell}{\ell+4W}\right)^2\right],\qquad
 L_\ell=\frac{W^2\psi(\delta,v)}{(\ell+W/2)^2},\qquad
 D_\ell=\int_0^1 Q_{(W+\ell)^2}(s)Q_{L_\ell}(s)\,ds .
$$
均依赖 B 的同一帧无噪三模分布。用 $V_z\ge W/2$、(4)、(6)，有
$$
 \frac{2\mathcal B_T(\ell)}{27 T}\ge
 \left(T^{-1}\int_0^T z(t)^2dt\right) C_\ell-D_\ell.\tag{7}
$$
事实上 $E p_t q_t L_\ell=E[(W_0+\ell)(W_T+\ell)L_\ell(X_t)]$，先用两端乘积不超过两端平方平均，再用非负随机量的同序重排上界。后者可按两层尾概率积分并上界于较小边际概率得到。该处理只用平稳性及原全场 Markov 性。

取 $\ell\to\infty$ 时，更直接地用 (4) 及固定盒支配收敛得到
$$
 \lim_{\ell\to\infty}\frac{2\mathcal B_T(\ell)}{27 T}
 \ge \frac{a^2}{2}M_e-E[W^2\psi(\delta,v)].\tag{8}
$$
右端若严格正，则四个原时距均可取共同充分大的有限 $\ell$。式 (7) 和 (8) 中的非多项式量由 B 总体单帧分布唯一确定，因为原高斯噪声特征函数处处非零。逆卷积的有限样本稳定性没有保证。若要只用多项式，利用 $A\delta w\le w^2/8+2A^2\delta^2$ 得
$$
 W^2\psi\le W^2\,2(2A^2\delta^2+B\delta v)^2
 \le 16 A^4 D^2+4B^2 a^2 D^2 S_e .
$$
与 (3) 一起用即可，代价是该上端通常很宽。任一单模单项式 $X^m\bar X^n$ 可用
$\sum_{j=0}^{\min(m,n)}(-\nu)^j j!\binom mj\binom nj Y^{m-j}\bar Y^{n-j}$
条件无偏还原，逐模相乘后平均。以上估计不要求知道 $P_d$，但不能保证右端在临界族为正。

## 4　保留隐藏和腿时，只需为不平衡区支付误差

在真实场上另定义
$$
 \mathcal N=\mathcal G^c\cap
 \{ |a|\|N\||D|>(27/4)\sqrt{S_b S_c}\},\qquad
 Q_-=E[\mathbf1_{\mathcal N}H^2 D^2].
$$
无需在实际数据中求算子范数，换成 $117\sqrt{S_d}+9\sqrt{S_e}$ 会扩大该集合，以下上界仍成立。逐场有
$$
 J_z\ge \tfrac18\mathcal T_0
 -\frac{32(117^2+9^2)}{729}\, z^2\mathbf1_{\mathcal N} H^2 D^2.\tag{9}
$$
在 $\mathcal G$ 上已证。一般有 $|K|\le2\|N\||y_b||y_c|$ 和 $\mathcal T_0\ge4\sqrt{S_b S_c}|y_b||y_c|$。故第二个坏集之外 $|2zDK/27|\le\mathcal T_0/4$，而 $\mathcal T_z\ge\mathcal T_0/2$。当 $S_b S_c=0$，上述消去直接由第二个坏集之外的条件得到。其余区域用 $W|y_b|^2|y_c|^2\le\mathcal T_0 G/2$，得
$$
 |2z DK/27|\le \mathcal T_0/4+(8/729)z^2\|N\|^2D^2G/W .
$$
再用 $G\le4 H W$ 和 $\|N\|^2\le(117^2+9^2) H$。

若 $|r_R|\le C R^2$，原物理零外场，$\ell\ge R$，存在与 $\ell,T,R$ 无关的正数 $c,C'$ 使
$$
 \boxed{\frac{\mathcal B_T(\ell)}{T a^2}
 \ge c Q_0-C' a^2 Q_- - O_m(R^{-m})\qquad (m>0).} \tag{10}
$$
证明调用 angular 附件中 thermal/score.md 第 1、4 节能量界。固定大常数 $M$，$\Pr(W+H>MR)\le C e^{-c'R^3}$，且各固定阶矩至多多项式。将积分按 (7) 的证明还原为两端 $W+\ell$ 与中间时刻函数的期望。当两端 $W$ 及中间 $W+H$ 均不超过 $MR$ 时，$(W_0+\ell)(W_T+\ell)/(\ell+V_z(X_t))^2$ 夹在两个严格正的常数间。这里用 $|a|\lesssim R^{-1/2}$ 和 $V_z\le W(1+w)^2$。其余事件由并集界、Cauchy 和上述矩界支付，权重上端始终不超过 $(1+W_0/R)(1+W_T/R)$。代入 (9)，用中间半窗 $z^2=a^2$ 即得。未用任何标准化高阶正矩。

因此对这一个组的正号，$a^2 Q_-=o(M_e)$ 已足够，可比对上一轮 $a^2 Q_1/Q_0$ 的要求。式 (10) 只提供下界，未给出上一轮 (12) 那样的相对渐近等式。

## 5　$Q_0$ 的无条件尺度下界

对 $i\in\{b,c,d,e\}$ 的实正交坐标 $x_i$，记 $s_i=\nabla_{x_i}\log\rho$。由 thermal/score.md 的单方向证明，对 $2\le p\le c_0 R^3$，
$$
 \||s_i|\|_{2p}^2\le C p R^2 .
$$
这是因为标量分数方程以 $|s|^{2p-4}s$ 测试时两边的 $2p-3$ 消去，再用 $E s^{2p}=-(2p-1)E[s^{2p-2}\partial_i s]$，得到标量界 $(2p-1)\||\partial_i b_{\rm drift}|\|_p$。后者导数范数由 $C R^2(1+\sqrt{\int\phi^4/R^2})$ 控制，其 $p$ 范的常数在此范围内统一。实、虚分量各用一次。

若非负 $f$ 只依赖 $i$ 之外的坐标，且 $E f>0$、$\|f\|_2/E f\le R^{O(1)}$，取整数 $p\asymp\log R$，插值得
$$
 E[f |s_i|^2]\le C R^2\log R\, E f .
$$
对不含 $x_i$ 的实向量 $l$，取 $f=|l|^2$，以 $(l\cdot x_i)l$ 分部积分并用 Cauchy 得
$$
 E(l\cdot x_i)^2\ge\frac{(E|l|^2)^2}{E[|l|^2 |s_i|^2]}
 \ge \frac{c E|l|^2}{R^2\log R}.
$$
先用常向量和固定阶分数得 $P_i\ge cR^{-2}$，再用 $l=\sqrt{S_j}(1,0)$ 得 $E S_i S_j\ge c P_j/(R^2\log R)$，交换 $i,j$ 同理。最后 $I_h$ 对三角 $\{b,c,h\}$ 内任一实二维腿都是线性型，$|l|^2=S_i S_j/2$，$i,j$ 为另两腿。所需归一二范是多项式，因为每次使用前已给出相应均值下端。故对 $h=d,e$，
$$
 \boxed{E I_h^2\ge
 \frac{c}{R^2\log R}\max_{i\ne j\in\{b,c,h\}} E S_i S_j
 \ge\frac{c}{R^4(\log R)^2}\max_{i\in\{b,c,h\}} P_i .} \tag{11}
$$
这补充了原先 $Q_0\gtrsim R^{-6}$ 的尺度。当有一条腿的功率明显大于 $R^{-2}$ 时可按实际幂提高。式 (11) 不需要三模独立或条件高斯。

## 6　可选的熵亏损条件

令 $D_e$ 为无噪单帧 $(X_b,X_c,X_e)$ 的联合律相对三条独立、方差各为 $P_i$ 的圆复高斯的 KL。这里允许真实相位和幅度任意相关。对 $0<\alpha<1/2$，
$$
 M_e\ge P_b P_c P_e\exp[-(D_e+\log C_\alpha)/\alpha],\qquad
 C_\alpha=\Gamma(1-\alpha)^2\Gamma(1/2-\alpha)/\sqrt\pi .
 \tag{12}
$$
证明取 $U=I_e^2/(P_b P_c P_e)$。参考律下它是三个单位指数振幅平方与独立均匀角的正弦平方之积，故参考 $E U^{-\alpha}=C_\alpha$。把参考密度按 $U^{-\alpha}$ 倾斜归一化，真实律对其 KL 非负，给 $-\alpha E\log U\le D_e+\log C_\alpha$。再用 Jensen。可先截断对数取极限。若仅有带噪 B 熵亏损上端，不能反推 $D_e$ 上端。

例如，当 $P_b/P_c$ 及其倒数、$P_H/P_e$ 和 $W/P,H/P_H$ 的四范均为 $R^{o(1)}$，其中 $P=E W,P_H=E H$，且 $P_H\le R^{1-\beta+o(1)}$、$\limsup D_e/\log R<\beta/2$，可取 $\alpha<1/2$ 足够大，使
$$
 a^2 Q_1/M_e\le R^{-\beta+\limsup(D_e/\log R)/\alpha+o(1)} .
$$
这里 $Q_1=E[HWG]\le4 E[H^2 W^2]$，$Q_-$ 也服从相同的上端。因而 angular 的大平移版本 (12)、(13) 适用，且 (10) 给正号。此处条件只要求固定八阶振幅矩和一个三模熵亏损系数，不要求所有阶标准化矩。真实临界族的这些上端尚未取得。

## 接口与核查

- 来源为 TIRG_Phase03_angular 中的 completion.md 和 prior/prior/prior/thermal/score.md。所有低模均在工程坐标，未把 $R$ 和 $\xi$ 等同。$R=3$ 没有和动量腿，不能用开发盒代替本节的两腿判据。
- 用 Python 3 与 SymPy 运行同目录 check.py，复核平方分解、系数、分块误差、读数校正以及关键标量不等式。脚本只核实代数，不验证临界假设。

**改进。** 同目录 shift.md 以真实稳态的短时路径平移，给出了条件 Fisher、平移相对熵和固定次数多项式的下界。其式 (S7) 去掉了式 (11) 两处对数，且允许静态条件化其余整场。
