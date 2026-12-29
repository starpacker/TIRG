# D-B04 · 原相机两条实荷线之间的有号和

[协作核算 f6c6492](https://github.com/starpacker/TIRG/blob/f6c6492179118655f0382ef18353f1039dac689d/reports/TIRG_BOUNTY_D-B04_worker/LINE_ZH.md) 保护了每条 $c\pm a$ 线内的真实协方差。这里把 **$c+a,c-a$ 及两个共轭荷组成四行四列，同时纳入两线之间的交叉项**。两个原相机分别有正下界，不要求功率相等、方向权与低荷解耦或旋转平均。另在[内部 $3b$ 实线](mean.md)证明含条件均值和完整非恒定乘子的正号。二者的行列范围不同。对原相机的均值项还给出[无噪预测的负部预算](budget.md)。

## 1　对象与结果

沿用 [ROUND2_ZH.md](https://github.com/starpacker/TIRG/blob/f6c6492179118655f0382ef18353f1039dac689d/reports/TIRG_BOUNTY_D-B04_worker/ROUND2_ZH.md)（下称 R2）第 1–4 节的真实连续主动稳态、薄壳、全低历史条件矩域与上游输入。原零外场，工程 $g_R=\pm.02\sqrt{3/R}$，$\tau_0\le\tau=r_R/R^2\le C$，$\tau_0\ge-1$，$\alpha=9+\tau$。快时间 $s=R^2t$，$\psi=X/\sqrt R$，$V=R^3$，$D=\nabla/R$，$K=-9D^2$（缩放 Laplacian），$\Pi$ 为原球 $B_R$ 的 Fourier 投影。归一 Haar 测度，实正交噪声，$\tilde g=\sqrt R g_R$，

$$
 d\psi=b(\psi)ds+\sqrt{2/V}\,dB_s,\qquad
 b(\psi)=-(K+\tau)\psi-\Pi\psi^3/18+9\tilde g\,\Pi|D\psi|^2.
$$

另用 $a=(1,0,0), b=(1,1,0), c_A=(1,2,0), c_B=(2,1,0)$ 表示原相机的模。$P$ 是固定外壳 $R-12\le |x|\le R$。条件 $\mathcal A$ 含截至切时的全部连续余部 $(I-P)\psi$ 历史，可加该余部的未来和独立探测噪声，也可含其函数。符号臂和播放顺序先固定再混合。假定 R2 的真实收缩、投影力尾和矩域成立，$R$ 充分大。设

$$
 m_x=E[X_x\mid\mathcal A],\quad
 C^\pi_{xy}=E[(X_x-m_x)\overline{(X_y-m_y)}\mid\mathcal A],\quad
 U=R^2 C^\pi.
$$

对给定 $j,k$，取 $q_\pm=j\pm k$，$\mathcal Q=\{\pm q_+,\pm q_-\}$，每个 $r=sj+tk$ 有唯一 $s,t=\pm1$。$z$ 取所有整数向量，$x=z+r,y=z+l$ 均须在 $P$，下式将此条件省写。令 $I(x)=1_{x\in B_R}$，

$$
\begin{aligned}
 D_r(z)&=I(z+sj)-I(z+tk)=I(x-tk)-I(x-sj),\\
 P_W&=E[W(|X_{q_+}|^2+|X_{q_-}|^2)],\\
 T_W(C)&=\tfrac12\Re\sum_{z\in\mathbb Z^3}\sum_{r,l\in\mathcal Q}
       E[W\bar X_r X_l D_r(z)\,C_{z+r,z+l}].
\end{aligned}
$$

这里 $1/2$ 只合并共轭项，$z$ 不受荷集限制。$0\le W\le1$ 对 $\mathcal A$ 可测，要求 $P_W\ge R^{-M}$ 对某固定 $M$ 成立。适用于原电影有界后验平方。对原电影权，协作者 LINE 第 4 节给出了从 $EW$ 到 $P_W$ 的充分条件。

下表为 $\liminf_R \alpha T_W(C^\pi)/(\pi_{\rm circ}P_W)$ 的下界，$\pi_{\rm circ}$ 为圆周率。每列单独使用，$c_A,b$ 和 $c_B,b$ 的核验各自保留所有行。负数表示本界未定号。

| $\tau_0$ | $c_A,a$ | $c_B,a$ | $c_A,b$ | $c_B,b$ | $b,a$ |
|---:|---:|---:|---:|---:|---:|
| $-1$ | .263908 | .243646 | −.142882 | −.142882 | −.185328 |
| $-.716$ | .398465 | .386414 | .000437 | .000437 | −.099037 |
| $-.45$ | .529137 | .523552 | .136976 | .136976 | −.016144 |
| $-.397$ | .555092 | .550661 | .163832 | .163832 | .000239 |
| $-.1$ | .694985 | .695487 | .306460 | .306460 | .087725 |
| $0$ | .738427 | .740071 | .350045 | .350045 | .114675 |

在 $-.717$ 与 $-.398$ 处，同一套外包对 $c,b$ 与 $b,a$ 的价格分别已落到零以下。阈值随 $\tau_0$ 降低只会增大（两个正根均单调，见脚本 caps），而式 (1) 的价格随阈值增大或 $\alpha_0$ 降低而变差。因此 $-.716,-.397$ 是本证书在千分位网格上的正号边界。它们是充分条件，不能解释为真实变号位置。

**另一组实际权重。** 按 [dc057f6 的联合两线归一](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/JOINT_ZH.md)，若只对 $r=\pm q_+$ 的两行将 $D_r$ 和 $D_r^f$ 乘同一正系数，$\tau_0=-1$ 时 A 取 $31/43$，B 取 $25/49$，下端分别为 **.211459、.126168**。按式 (1)–(2) 把每个块的对应两行先乘权再分解即可。与等权之间的任意比例也按线性插值有界。这两个系数来自[原静态 Hodge 行](../../tirg_actual_low_path_KL_tail_unwhitened/ACTUAL_CAMERA_HODGE_ROWS.md)，采用该试探时还须恢复各自的公共负因子。协作原表已对四种情形给出 .155、.144、.112、.035 的下界，本包在吸收其方向导数界后，用几何频簇方差和两侧不同的衰减率进一步提高了下界，并通过 [跨历史转移](../feedback/route.md) 处理新增历史的均值差平方。

各列均为限定子和，跨列仍有交叉项。相同数值不表示真实条件期望相等。尤其不能将两列下界相减来判断相机差。该表未假定实际临界调谐符合某一行。

## 2　主动场四次势的定量尾

这里采用 [dc057f6 的 JOINT 第 2 节](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/JOINT_ZH.md) 对**方向导数自身**应用 Bernstein，再按质量窗定量优化并改为单时指数尾。设 $Z=\int\psi^2,\ Q=\int\psi^4,\ H=\|\Pi\psi^3\|_2,\ A=\int|D\psi|^4,\ B_*=\int\psi^2|D\psi|^2$。取以下阈值。

| $\tau_0$ | $z_*$ | $q_*$ |
|---:|---:|---:|
| $-1$ | 21.735 | 714.46 |
| $-.716$ | 17.428 | 484.22 |
| $-.45$ | 13.752 | 322.46 |
| $-.397$ | 13.074 | 296.02 |
| $-.1$ | 9.697 | 179.59 |
| $0$ | 8.738 | 151.08 |

则 $\Pr(Z>z_*\ \text{或}\ Q>q_*)\le C e^{-cV}$。对 $Z$ 用 R2 第 5 节径向计算前的平方配平，

$$
 \tfrac12 LZ\le 4.19-\tau_0 Z-(1/18-9\tilde g^2/16)Q
 \le4.19-\tau_0 Z-(1/18-.0972/144) Z^2.
$$

确实 $\int\psi|D\psi|^2=-\frac12\int\psi^2D^2\psi$ 且 $\|D^2\psi\|_2\le\|D\psi\|_2$。右端于 $z_*$ 严格负且其后递减，$d[Z]/ds=8Z/V$，在略小于 $z_*$ 的阈值以上用 $e^{\lambda VZ}$，$\lambda$ 取小常数，即得指数尾。可先用上截断凹复合函数再取极限。

任意单位 $v$ 满足 $\|D_v^2\psi\|_4\le\|D_v\psi\|_4$。一个直接证明用 $[-1,1]$ 上的恒等式
$$
 t=\frac{8}{\pi_{\rm circ}^2}\sum_{m\ge0}
 \frac{(-1)^m\sin((2m+1)\pi_{\rm circ} t/2)}{(2m+1)^2}
$$
（折线奇延拓的 Fourier 级数）。把 $i\sin$ 写成两个平移之差的一半，系数绝对和为 1。作用在 $D_v\psi$ 上即得。分部积分和 Hölder 给

$$
 \int(D_v\psi)^4\le3(\int\psi^2(D_v\psi)^2)^{1/2}
                   (\int(D_v\psi)^4)^{1/2}.
$$

移项平方，再对单位球均匀平均，用两阶和四阶方向矩 $1/3,1/5$ 得 $A\le15 B_*$。原球实正交基平方和为 $N_R=\#B_R$，$N_R/V<4.19$ 对充分大 $R$ 成立。Itô 公式和配平方给

$$
\begin{aligned}
 \tfrac14 LQ
 &\le -27B_*-\tau_0 Q-H^2/18+9|\tilde g|H\sqrt A+3(N_R/V) Z\\
 &\le -\tau_0 Q-c_Q H^2+3(4.19)Z,\qquad
 c_Q=1/18-.0972\cdot15/108 .
\end{aligned}
$$

因 $H^2\ge Q^2/Z$，在 $Z\le z_*,Q\ge q_*-.01$，只需 $t=(q_*-.01)/z_*$ 满足 $c_Q t^2+\tau_0 t>3(4.19)$ 且 $2c_Q t+\tau_0>0$。于是稍减小 $c_Q$ 仍有负号，故 $LQ\le-cH^2$。$d[Q]/ds=32H^2/V$。对 $Q$ 取测试函数 $F$，令 $F'(u)=e^{\lambda V\min(u,q_*+1)}$，折点可在 $q_*$ 上方光滑化并保持 $F''\le\lambda V F'$。小 $\lambda$ 时上述区域内 $LF\le-c' F' H^2$。在 $Q<q_*-.01$ 的正项成本至多多项式乘 $e^{\lambda V(q_*-.01)}$。在 $Z>z_*$ 用带限粗界和 $Z$ 指数尾，至多多项式乘 $e^{\lambda V(q_*+1)-c''V}$。取 $\lambda$ 充分小，对稳态积分即得 $Q$ 所需尾。仅需固定时刻的尾，后续乘确定性核作期望积分，不涉及随机挑选最大时刻。

## 3　固定差频簇上保留正交项

以下调用 R2 第 2–4 节的两个估计。设 $w\ge0$ 是 $\mathcal A$ 可测，$w\lesssim RZ,\ Ew\ge R^{-M'}$。$M$ 是有限种确定性算子范一致有界矩阵的线性组合，系数为一致有界的低历史随机数，$M\succeq0$。矩阵可随 $R$ 变化。则

$$
\begin{aligned}
 E[w\,{\rm tr}(MU)]&\le \alpha^{-1}E[w\,{\rm tr}M]+o(R^2 Ew),\\
 (E[w\,{\rm tr}M])^2&\le E[w\,{\rm tr}(MU)]\
    \left\{\tfrac12 E[w\int {\rm tr}(M B_s^* B_s)ds]+o(R^2 Ew)\right\}.
\end{aligned}
$$

上式第二个右因子的含义是存在一个绝对值为 $o(R^2 Ew)$ 的加性误差。$B_s=\chi' P-\chi b'(\psi_s)P$，$\chi$ 是支撑在 $[-\log R,\log R]$ 的归一双侧指数窗 $(e^{-L\alpha |s|}-e^{-L\alpha\log R})_+/(1-e^{-L\alpha\log R}),L\ge1$。这里用 R2 的删噪比较和适应布朗得分，后者使所有低路径变分为零，权不进 Itô 积分。原证明允许任一固定 $L$，亦见 LINE 第 2 节。$w$ 的条件只用于 R2 式 (2) 的带权误差吸收，允许把小系数放在 $M$ 而无需分组权各有下端。

对每个 $z$ 的单位向量 $v$，其支撑为 $z+r,r\in\mathcal Q$ 在壳内的分量，设 $\rho=(\sum|v_{z+r}|)^2$。含非零掩码的块必有 $|z|=R+O(1)$，故
$Dv=i(z/R)v+O(R^{-1}\sqrt\rho)$ 一致逐点成立。定义
$$
 F_s v=\Pi[\psi_s^2 v/6-18\tilde g D\psi_s\cdot Dv].
$$
在 $\Pi$ 之前先取二范平方，零阶与一阶主部相对为纯虚，交叉项严格为零。$\|v\|_\infty\le\sqrt\rho$。由此

$$
\begin{aligned}
 \|F_s v\|^2 &\le \rho(Q/36+.3888Z)+O(\rho(Q+Z)/R),\\
 0-O(\rho\sqrt Z/R^2)&\le\Re\langle v,F_s v\rangle
          \le \rho Z/6+O(\rho\sqrt Z/R^2).
\end{aligned}
$$

第二行用 R2 第 5 节的分部积分，$|v|^2$ 只有固定差频。下面进一步降低第二行上端。

**利用非零差频的唯一性。** 在有非零常数掩码差的块中，$j,k$ 线性独立，且四顶点 $z\pm j\pm k$ 至多保留三个。否则四边中点均在球内，$D$ 全零。任意三个顶点的有序非零差频互异。因此对支撑于此块的单位向量 $v$，精确有
$$
 b_v=\int(|v|^2-1)^2=1-\sum_i |v_i|^4 .
$$
这里左侧 $v$ 是 Fourier 多项式，右侧 $v_i$ 是频率系数。由中心化 Cauchy，
$$
 \int\psi^2|v|^2\le\min\{\rho Z,\,Z+\sqrt{b_v(Q-Z^2)}\}\le m_v,
$$
其中 $m_v$ 取 $\rho z_*$ 与 $\sqrt{(1+b_v)q_*}$ 的较小者。若 $(1+b_v)z_*^2\le q_*$，还可取与 $z_*+\sqrt{b_v(q_*-z_*^2)}$ 的最小值。最后一步来自在 $0\le Z\le z_*$ 上最大化。单点投影也有此结论，取 $b_v=0$。这一步在固定簇内使用真实势二阶矩与四阶矩的同一约束。

**过去和未来分别选窗。** 把 $B_s v=(\chi'+\alpha\chi)v+\chi F_s v+O(\chi/R)$ 代入。负时半窗、正时半窗的衰减倍数分别取 $L_-,L_+\ge1$，各自按上面的 $\chi$ 归一，两侧在 0 连续，故得分公式不变。未来半窗 $\chi'+\alpha\chi\le0$，过去半窗 $\int\chi(\chi'+\alpha\chi)=(1+1/L_-)/2+o(1)$。第 2 节的指数例外项按期望积分可忽略。对同一向量类型的非负秩一投影和 $M$，每单位迹的括号上价为 $\alpha K$，其中 $\alpha_0=9+\tau_0$，$C_*=q_*/36+.3888 z_*$，
$$
 \beta=\frac{m_v}{12\alpha_0},\qquad H_*=1+\frac{\rho C_*}{\alpha_0^2},\qquad
 K=\frac{L_-+L_++H_*(1/L_-+1/L_+)}{4}+\beta(1+1/L_-).
$$
取 $L_-=\sqrt{H_*+4\beta},\ L_+=\sqrt{H_*}$，则下界为
$$
 E[w\,{\rm tr}(MU)]\ge
 \alpha^{-1}G(\rho,b_v)\,E[w\,{\rm tr}M]-o(R^2 Ew),\qquad
 G(\rho,b_v)=\left((L_-+L_+)/2+\beta\right)^{-1}.
 \tag{1}
$$
此处对有界个类型分开取窗。每型总迹即使很小也可用 $x^2/(a x+b)\ge x/a-b/a^2$，$x\ge0,a>0,b>0$。所有投影和的系数均在做期望估计后才合成，不假设电影噪声与场权相互独立。

## 4　联合相位、任意幅度比和有限证书

将分母功率随机因子提取为
$w=W\max(|X_{q_+}|^2,|X_{q_-}|^2)$，$P_W/2\le Ew\le P_W$。两个幅度归一后为 $(1,t)$ 或 $(t,1)$，$0\le t\le1$，零功率事件任定。按 $q_+,-q_-,-q_+,q_-$ 排序，保留 $z+r$ 在壳内者，幅度列为 $p$，相位对角阵为 $E$，$D$ 为该块的掩码差列。设 $d=D\odot p$，定义

$$
 M_z(t)=E(dp^\top+pd^\top)E^*/2 .
$$

于是 $T_W(C^\pi)=E[w\sum_z{\rm tr}(M_z(t)U_z)]/(2R^2)$。$U_z$ 取对应压缩。两条实线的相位完全保留。写 $n=p^\top p,\ s=d^\top d,\ h=p^\top d$，正负部迹为
$\ell_\pm=(\sqrt{ns}\pm h)/2$。若 $\ell_+>0$，正特征向量正比于
$E(d+\sqrt{s/n}\,p)$，故 $\rho,b_v$ 均可直接由幅度计算。固定 $t$，同一掩码类型的非负部在所有 $z$ 上求和。每一频率仅覆盖至多四次，相位和选型权仅以有限种有界系数进入，故 §3 的上下界适用。每块的加权有号下界使用
$$
 \ell_+ G(\rho,b_v)-\ell_- .
$$
若 $\ell_+=0$，第一项取零。权和功率相关不影响相位消去后的价格。

只在 $t=i/N,\ 0\le i\le N=32$ 上计价。相邻值 $t_0,t_1$ 间，$t=(1-\lambda)t_0+\lambda t_1$ 满足精确恒等式

$$
 M_z(t)=(1-\lambda)M_z(t_0)+\lambda M_z(t_1)
       -\lambda(1-\lambda)N^{-2}M_z^{\rm var}.
$$

$M_z^{\rm var}$ 是只保留变化的那一个单位幅度实线所得矩阵，即另一幅度为零。将低可测区间选择和插值系数放入矩阵，端点价格仍有效。对末项用 §3 上界，只计其正迹。记 $L_i$ 为各端点有号下界之和除以 $2\pi_{\rm circ}R^2(1+t_i^2)$ 后的极限，$B$ 为两个单线正迹除以 $2\pi_{\rm circ}R^2$ 后极限的最大值。若端点最小值为负，分母插值的多计也要扣回。统一有效下界是

$$
 \gamma=\min_i L_i-\frac{B+\max(0,-\min_i L_i)}{4N^2}.
 \tag{2}
$$

因为 $1+t^2$ 的线性插值为 $1+t^2+\lambda(1-\lambda)/N^2$，而 $1+t^2\ge1$。此式对任意随 $R$ 变化的实际相对幅度成立。不会把低概率小区间的误差除以它本身的概率。

## 5　角域和原量纲

沿 R2 第 6 节的固定移位格线计数。只要块中有非零 $D$，某个 $x=z+r$ 满足 $|x|\ge R-|j|$，其余在球内的 $y$ 自动在宽 12 壳内，因为 $|j|+2\max|q_\pm|<12$。因此几何计算只需列出所有移位 $sj,tk,r$ 的入球次序。对任一单位方向 $\omega$，按内积从小到大排序，任意相邻两点 $u,v$ 的前缀掩码格点数除 $R^2$ 的角极限为 $\omega\cdot(v-u)d\Omega$。确切地，离开排序平局邻域后，格点归属只需检查这两点，沿 $v-u$ 的本原线计数两球端点。平局邻域费用可用有限个单移位损失极限压到任意小。这里所有频率均在同一平面，方位角由移位差的垂线切割，端点为平面单位向量 $e_1,e_2$。再除 $\pi_{\rm circ}$ 的结果为
$$
 \tfrac12 \det(v-u,e_2-e_1)
$$
因为极角上的 $\sin^2$ 积分为 $\pi_{\rm circ}/2$。故只要整数射线和平方根可复算全部极限。

[check.py](check.py) 按 (2) 以分数计算，平方根用整数开根向两侧外扩到 $10^{-24}$ 网格，另核对每行净迹与 $|j|-|k|$ 相容。运行 python -B check.py，无需外部数据。输出的微单位为向下截断。此项仅核验角域、谱分解和解析常数。

按 R2 第 7 节在完整固定外壳恢复原非恒定系数，具体定义见 [mean.md](mean.md)。以 $D_r$ 换成 $D_r^f$，所得记 $T_W^f$。$m_{\rm abs}=18/(18+3m_R/R^2)$，参照 $m_R\ge0$ 且 $m_R/R^2$ 有界。固定差频列重叠有界，由 §3 对 $M=I$ 的上界和半正定 Cauchy，

$$
 2u_Rg_R^2 T_W^f(C^\pi)
   =\frac{m_{\rm abs}}{1250}T_W(C^\pi)+O(P_W/R),
 \qquad u_R=R/3.
$$

对表内正格，这一二驱动候选子和相对 $p_BJ_B$ 的阶为 $P_W/(p_BJ_B)$。按[固定臂口径](../../TIRG_Phase03_BOUNTIES_20261229/integration/FIXED_ARM_JB_CONVENTION.md)，只在正驱动前放与逆放混合中取原 B 后验方向平方 $W$ 时有 $EW=J_B^2$。四臂交叉标记平方只给不等式。若 $EW=J_B^2$ 有有限幂下端，R2 的径向尾和 LINE 的读出分部积分给
$$
 c_\varepsilon R^{-2}J_B^{1+\varepsilon}/(D_R p_B)
 \ \le\ P_W/(p_BJ_B)\ \le\ C R J_B/p_B .
$$
这里 $\varepsilon>0$ 任意，$D_R$ 是 LINE 式 (3) 的读出代价，可选其中任一实线。该范围不能判定谁主导。实际未中心化、宽带完整逆相对回返、其他列、播放方向有号核与独立临界尺度仍决定最终结果。相机和五帧 $h=.004$ 均未改动，未使用确认集或生成物理样本。
