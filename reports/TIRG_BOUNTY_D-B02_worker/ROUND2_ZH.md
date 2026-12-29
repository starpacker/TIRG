# D-B02 第二轮　真实低历史下的方向涨落界

在原固定物理驱动 M1 的**已收缩、固定宽度外壳**上，给定真实低历史后，任意一个由这段历史选出的壳方向，物理均方涨落至多为常数乘 $R^{-3}$。因此普通二次量中最危险的均值方向在工程方差上还多省一幂。此结论不需要第一轮的空间尖峰前提 (7)。没有核实临界质量族落在收缩窗内，没有把低历史换成五帧相机，也没有判定 $Jp$ 主导或通过 Gate D。

## 1　范围和结论

符号沿用悬赏板 813cc4a583155d6f5d0238eb9ebed7a07ddd816a 的 D-B02 与本目录第一轮报告。归一化 Haar 积分，$\|\cdot\|$ 为实空间二范，$[\cdot]_p$ 为概率 $L^p$ 范数。物理时间 $s=R^2 t_{\rm eng}$，场 $\psi=X/\sqrt R$，$q=2/R^3$，$D=\partial/R$，$\Delta=\operatorname{div}_R D$。$\Pi$ 为保留零模的原实 Fourier 球，$N=\operatorname{rank}\Pi=O(R^3)$。在任一固定驱动符号的真稳态上
$$
 d\psi=b(\psi)ds+\sqrt q\,dW,\qquad
 b(z)=9\Delta z-\tilde r z-c\Pi z^3+g\Pi|Dz|^2,
 \quad c=1/18,\quad g=\pm 9\cdot .02\sqrt3 .
$$
$W$ 在实正交基里为标准布朗运动。$P$ 是原球内 $R-w\le|k|\le R$、$w=O(1)$ 的成对模投影，$n=\operatorname{rank}P=O(R^2)$。写 $x=P\psi, L=(I-P)\psi$，$\mathcal L$ 表示直至时刻 0 的整个真实连续低历史，$\pi=E[\cdot\mid\mathcal L]$。输入为 $|\tilde r|\le C$ 及对所有全场 $z$ 与 $Pv=v$
$$
 \langle v,b'(z)v\rangle\le-\kappa\|v\|^2,\qquad \kappa>0\quad\text{与 }R\text{ 无关}. \tag{1}
$$
例如沿用 D-B10 的充分条件 $\tilde r\ge-1$、$w/R\le1/25000$、$\kappa=.05$。这里以 (1) 为上游输入，不外推到宽高块、小盒或给定临界质量。第 2 节给出所需径向矩和壳估计的简证。

**定理。** 对每个固定 $1\le p<\infty$，任意联合可测 $F(\mathcal L,x)$，在 $x$ 上一致 1-Lipschitz，有
$$
 \boxed{[F-\pi F]_p\le C_p\sqrt q.} \tag{2}
$$
若 $F(\mathcal L,0)$ 不可积，左侧约定为减去此偏移后再条件中心化。以下总取此偏移为零。常数与 $F,R$ 无关。定理给出对真实历史平均的全阶矩，未主张每条低路径逐点满足同一方差常数。证明见第 3–8 节。第 9 节另给出保留原收缩率的高概率算子上界。

令 $\mu=\pi x,\ \delta=x-\mu$。在 (2) 中取 $F=\langle v(\mathcal L),x\rangle$，$v$ 取 $\pi\delta\delta^*$ 最高特征空间的一个可测单位向量。可用该空间的正交投影作用于首个投影非零的坐标向量再归一来选择。条件 Jensen 给
$$
 [\|\pi\delta\delta^*\|_{\rm op}]_p\le C_p q,
 \qquad [\|\Sigma\|_{\rm op}]_p\le C_p R^{-2},\qquad
 \Sigma=R\pi\delta\delta^*. \tag{3}
$$
工程 $H=\sqrt R\,x, m=\pi H$。任意低历史可测、算子范一致有界的壳矩阵 $M$，有
$$
 [m^*M^*\Sigma M m]_p\le C_p R^{-1}. \tag{4}
$$
仅用了 $[\|m\|]_{2p}\lesssim_p\sqrt R$ 和 (3) 的更高阶。这比上一轮的 $R^{1-\alpha+o(1)}$ 更强。对非负、积分至多一的快核及 $|u|\le1, E u^2\lesssim p_B^2$，
$$
 \int k_R E[u^2 m^*M^*\Sigma M m]\,dt
 \le C_p R^{-1}p_B^{2-2/p}. \tag{5}
$$
对第二个 $|v|\le1, E v^2\lesssim J_B^2$，以 $|uv|$ 代替 $u^2$ 得 $C_p R^{-1}(p_BJ_B)^{1-1/p}$。若相应尺度各有独立的有限幂下端，可写成 $R^{-1+o(1)}$ 乘原标记因子。否则保留 (5)，或由 Young 对每个给定 $D_0$ 写成 $C_{D_0}(p_B^2+R^{-D_0})$，混合项同理。无条件地把极小标记直接从平均界中提出会丢失信息。

## 2　只用壳收缩、四次矩与带限几何

先令 $A=9\Delta-\tilde r$。将 (1) 用于 $(1-a)z$ 并除以 $1-a$， $a>0$ 足够小。主动项恰好相同，额外的 $-a A/(1-a)$ 有界，保留了 $-3ca\|zv\|^2$。沿连接 $z$ 和 $y$ 的线段积分，$d=y-z=Pd$ 时
$$
 -\langle d,b(y)-b(z)\rangle\ge \kappa_0\|d\|^2+c_0(\|yd\|^2+\|zd\|^2) \tag{6}
$$
其中 $\kappa_0,c_0>0$，用到 $\int_0^1(z+ud)^2du\ge (y^2+z^2)/6$。

全场稳态有 $[\|\psi\|_4]_p\le C_p$。为说明无需空间上确界，记 $Q=\int z^4$。按上游投影三次力生成元计算，
$$
 \mathcal G Q\le C(1+Q)-c_1\|\Pi z^3\|^2,\qquad
 \Gamma_Q=q\|\nabla Q\|^2=16q\|\Pi z^3\|^2 .
$$
动能项非正，$\|Dz\|_4\lesssim\|z\|_4$ 来自在略大频球上光滑延拓乘子，故主动项由 Young 吸收。且 $\|\Pi z^3\|^2\ge Q^{3/2}$，由与 $z$ 配对即得。对 $(1+Q)^k$，每个固定整数 $k$ 在充分大 $R$ 有 $8q(k-1)/(1+Q)\le c_1/2$，于是 $\mathcal G(1+Q)^k\le C_k-c_k(1+Q)^{k+1/2}$。用递增凹截帽、平稳性和 Fatou 去帽，得到所述全阶矩。对固定 $R$ 的真方程亦由 $\mathcal G Q$ 上界局部化排除爆炸。

壳内有
$$
 \|v\|_4+\|Dv\|_4\lesssim R^{1/4}\|v\|,\qquad
 \|v\|_\infty+\|Dv\|_\infty\lesssim R\|v\| . \tag{7}
$$
沿用 D-B01 的简证，把壳按最大绝对坐标的轴和符号分为六块。同块和频 $a$ 有 $|a|\gtrsim R$，其分解数至多 $CR$。确实，格点加厚为互不相交的单位立方体后落在两中心 $0,a$ 的固定宽壳交内。两距离 $r,s$ 的体元为 $2\pi rs\,dr\,ds/|a|$，交体积为 $O(R)$。逐块平方的卷积系数用 Cauchy，求和再用三角不等式即得四范。上确界只用壳秩。以下也使用全场粗界 $\|z\|_\infty+\|Dz\|_\infty\lesssim R^{3/2}\|z\|$。

## 3　有限网格是证明工具，末端仍给定连续低历史

以下称一次异常为可忽略，指对每个固定 $D_0$，其概率为 $O_{D_0}(R^{-D_0})$，对非负误差也用同样记号。取固定 $\epsilon=1/100$，$T=A_0\log R$。常数 $A_0$ 最后只需足够大。记 $t_j=-T+jh$，$J=\lceil TR^{64}\rceil, h=T/J$。此处 $h$ 只是辅助证明网格，与相机帧距无关。

$\mathbb P$ 为真法则。保留 $-T$ 前低历史和真联合初态，在 $[-T,0]$ 取辅助法则 $\mathbb Q$，在每格内用冻结漂移 $b_R(\psi_j)$，其中 $b_R(z)=b(z)$ 于 $\|z\|\le R$，在 $\|z\|\ge2R$ 为零，中间用二范球的光滑截帽。仍有同一强度的连续布朗噪声，$\psi_j=\psi_{t_j}$。全局 $\|b_R\|\le CR^6,\ \|b_R'\|_{\rm op}\le CR^5$ 由粗界可得。辅助法则下 $\sup_s\|\psi_s\|$ 的各固定阶矩至多多项式增长，由初态、全局漂移和累计噪声直接得到。

**换测度引理。** 两种法则的可忽略事件可双向传递。另在共同好事件 $\mathcal A$ 上，任意非负路径泛函 $Y$ 满足
$$
 E_{\mathbb P}(Y1_{\mathcal A})\le C(E_{\mathbb Q}Y^2)^{1/2}. \tag{8}
$$
取 $\mathcal A$ 为至 0 未触发以下停止规则，$\|\psi_s\|\ge R/2$ 或格内增量 $\|\psi_s-\psi_j\|\ge h^{1/4}$。真法则下节点出界可按第 2 节的全阶矩并界，至首停漂移贡献 $CR^6h\ll h^{1/4}$，各格噪声上确界的任意固定阶范至多 $C_p\sqrt h$，从而提前停止可忽略。停前
$$
 q^{-1}\int\|b(\psi_s)-b_R(\psi_j)\|^2ds\le C T R^{13} h^{1/2}=o(1).
$$
对停下的路径，两方向 Girsanov 指数密度二矩均有常数上界，因为括号有上述确定性界。局部强唯一性保证停下的分布正确，初始过去无额外似然。Cauchy 即得 (8) 及反向式，也使辅助法则的提前停止可忽略。故后文无需拿一项固定阶网格误差去乘负幂 $h^{-1}$。

**单轨道好事件。** 在真法则下所有节点的 $\|\psi_j\|_4\le R^\epsilon$ 除可忽略异常外同时成立。还可找到完全由低路径决定的共同壳预测 $a_s$，使得
$$
 \max_j\|x_j-a_{t_j}\|\le R^{-1/2+\epsilon}. \tag{9}
$$
具体从 $-2T$ 时刻取零值，解 $\dot a=P b(L+a)$。固定连续 $L$ 下 (1) 与 $P b(L)$ 有界保证每条有限时间解存在。真误差 $e=x-a$ 满足对每个偶整数 $p\ge2$，
$$
 \frac{d}{ds}(E\|e\|^p)^{2/p}
 \le -2\kappa(E\|e\|^p)^{2/p}+q(n+p-2).
$$
这由 Itô 和 Hölder 直接给出，零点可正则化。$A_0$ 取到 $e^{-\kappa T}\le R^{-1}$，在 $[-T,0]$ 的逐时各阶范均为 $O_p(R^{-1/2})$，再对多项式个节点并界。此处 $O_p$ 常数只依赖固定矩阶及定理常数。由换测度引理，以上两个好事件在辅助法则也成立。尤其，两条共用同一真实低历史变量的辅助后验轨道只要各自满足 (9)，差的二范即在全部节点小于 $2R^{-1/2+\epsilon}$。不要求两条轨道给定低历史后独立。

## 4　两端布朗噪声的统一算子界

设 $\ell=R^{-1/4}$。按节点将 $[-T,0]$ 分成长度在 $[\ell/2,2\ell]$ 内的不交小段。对单条辅助轨道定义
$$
 Z_j=\psi_{j+1}-\psi_j-h b_R(\psi_j)=\sqrt q\,(W_{j+1}-W_j),\qquad
 C_z(v,u)=-3c\,zvu+g\,Dv\cdot Du .
$$
$Z_j$ 含低噪声和高噪声。所有小段 $[t_a,t_b]$、所有前缀 $a\le k\le b$，定义壳上的双线性及三线性型
$$
 U_{a,k}(v,u)=\sum_{j=a}^{k-1}\langle Z_j,C_{\psi_j}(v,u)\rangle,\qquad
 V_{a,k}(v,u,r)=\sum_{j=a}^{k-1}\langle Z_j,vur\rangle .
$$
配对已自动保留原 $\Pi$。算子范各对独立壳单位球取上确界。除可忽略异常外，
$$
 \|U_{a,k}\|_{\rm op}\le C\sqrt\ell\, R^{-1/4+2\epsilon},\qquad
 \|V_{a,k}\|_{\rm op}\le C\sqrt\ell\, R^\epsilon. \tag{10}
$$
这里的概率只对**单条未条件化辅助轨道**计算。稍后轨道配对可以依赖整段未来，届时只用 (10) 的确定性后果。

**双线性型。** 对 $\Pi$ 的实正交基 $e_i$，记对称矩阵
$\langle u,M_i v\rangle=\sqrt q\langle e_i,C_{\psi_j}(v,u)\rangle$。在节点四范超过 $R^\epsilon$ 时将该步系数置零，仍为可预测系数。取壳正交基 $u_d$，则
$$
 \begin{aligned}
 \sum_i\|M_i v\|^2
 &\le Cq\sum_d\int(\psi_j^2 v^2 u_d^2+|Dv|^2|Du_d|^2)\\
 &\le Cqn(\|\psi_j\|_4^2\|v\|_4^2+\|v\|^2)
 \le CR^{-1/2+2\epsilon}\|v\|^2 .
 \end{aligned} \tag{11}
$$
用了成对 Fourier 基的平方和与 (7)。累积对称矩阵鞅 $Y$ 在每格内按 $\sum M_i\,dW_i$ 插值。若 $\sum M_i^2\preceq B I$，则
$E\operatorname{tr}e^{\theta Y_s}\le n e^{\theta^2 B(s-t_a)/2}$。在 $Y$ 的本征基里，迹指数二阶导的差商为 $\theta^2\int_0^1 e^{\theta((1-r)y_i+r y_j)}dr$，由两端值算术平均控制。代入 Itô 得漂移至多 $\theta^2 B\operatorname{tr}e^{\theta Y}/2$，局部化后用非负超鞅即可。对正负号优化 $\theta$，再对多项式个前缀并界，得 (10) 第一式。第 3 节已保证置零例外可忽略。

**三线性型。** 固定前缀，记 $Z=\sum_{j=a}^{k-1}Z_j$。它是协方差至多 $2q\ell I$ 的中心高斯。参数为三份壳二范单位球，取空间上确界的最大距离 $\rho$。由 (7)，高斯过程 $\langle Z,vur\rangle$ 的增量标准差至多
$$
 C\sqrt{q\ell}\,R^{1/2}\rho\le C\sqrt\ell\,R^{-1}\rho .
$$
单份壳球在空间上确界的覆盖数满足
$$
 \log N(t)\le C+C R^2\log(2R)/t^2. \tag{12}
$$
证明取壳标准高斯 $G$。点方差至多 $n$，用间距 $c/R$ 的 $O(R^3)$ 个格点及带限 Bernstein 不等式，得 $P(\|G\|_\infty\le C R\sqrt{\log(2R)})\ge1/2$。把 $G$ 乘 $\sigma=t/(C'R\sqrt{\log(2R)})$，中心半径 $t/3$ 球质量至少一半。对任一二范至多一的平移，质量至少乘 $e^{-1/(2\sigma^2)}$，由对称集合内相反点的线性密度因子平均不小于一。极大 $t$ 分离集的这些平移球互不相交，故得 (12)。

从 $t_0=CR$ 的零点单网开始，逐层二分至 $t_K\le R^{-5}$，各层用三份网的积。距离至多 $3t_{k-1}$ 的相邻层点对数至多 $\exp(C+C R^2\log(2R)/t_k^2)$。高斯尾与并界使每层所有这些差同时至多
$$
 C\sqrt\ell\,R^{-1}t_{k-1}
 \left(\log R+ R\sqrt{\log(2R)}/t_k\right)
$$
除 $O(e^{-c\log^2 R})$ 异常外成立。沿最近网点链求和至多 $C\sqrt\ell(1+\log R)^2$。最后一层剩余差由 $\|Z\|\lesssim\sqrt\ell$ 与 (7) 直接给 $C\sqrt\ell R^{1/2}t_K$，上述二范界由 $N=O(R^3)$ 和高斯平方和尾得。对前缀并界给 (10) 第二式。这里需要的是三线性噪声的算子范，若仅用 $\|Z\|_\infty$ 逐点乘积，会损失关键正幂。

## 5　两条共低历史轨道的确定性能量

以下 $y_j,z_j$ 表示两条完整场轨道，满足 $(I-P)y_j=(I-P)z_j=L_{t_j}$。假设它们均在第 3、4 节的单轨道好事件内。令
$$
 d_j=y_j-z_j=P d_j,\quad \dot d_j=(d_{j+1}-d_j)/h,\quad
 B_j=b(y_j)-b(z_j),\quad D_j^0=\dot d_j-B_j,
$$
$$
 w_j=e^{\lambda t_j},\quad
 E_0=\sum_{j=0}^{J-1}h w_j\|D_j^0\|^2,\qquad
 E=E_0+w_0\|d_0\|^2 .
$$
$\lambda>0$ 为足够小的固定数。$D_j^0$ 含低分量 $-(I-P)B_j$，该项保留正号平方。令 $a_j^2=\|y_j d_j\|^2+\|z_j d_j\|^2$。我们有
$$
 \max_{0\le j\le J}w_j\|d_j\|^2+
 \sum_{j<J}h w_j(\|d_j\|^2+a_j^2)\le C E, \tag{13}
$$
$$
 \sum_{j<J}h w_j\|\dot d_j\|^2\le C R^{1/2+2\epsilon} E . \tag{14}
$$
先将
$\|d_{j+1}\|^2-\|d_j\|^2=2h\langle d_j,B_j+D_j^0\rangle+h^2\|\dot d_j\|^2$
乘 $w_{j+1}$，左端改写为带权平方差，余项至多 $C\lambda h w_j\|d_j\|^2$。用 (6)、Young 及粗界 $\|B_j\|\le C R^5\|d_j\|$，$h R^{10}=o(1)$，吸收得 (13)，常数对小 $\lambda$ 一致。再用 $\dot d_j=P(D_j^0+B_j)$。壳单位向量 $v$ 配对 $P B_j$ 时，三次差由 $\|v\|_4(\|y_j\|_4+\|z_j\|_4)a_j$ 控制，主动差由 $\|v\|_4(\|Dy_j\|_4+\|Dz_j\|_4)\|Dd_j\|$ 控制。故 $\|P B_j\|\lesssim R^{1/4+\epsilon}(a_j+\|d_j\|)$，这给 (14)。没有对完整 $B_j$ 要求这个较强估计。

以下两项控制按小段分部积分的代价。令
$$
 \mathcal V=\sum_{j<J} w_j(\|d_j\|+\|d_{j+1}\|)\|d_{j+1}-d_j\|
       +\sum_{j<J}(w_{j+1}-w_j)\|d_{j+1}\|^2 .
$$
由 (13)、(14)、Cauchy，$\mathcal V\le C R^{1/4+\epsilon}E$。在每个小段取最后左端点 $b-1$，用该段带权平均值及段内总变差估计其值，有
$$
 \sum_{[a,b]}w_{b-1}\|d_{b-1}\|^2+\mathcal V
 \le C(\ell^{-1}+R^{1/4+\epsilon})E . \tag{15}
$$
这里及以下 $[a,b]$ 遍历第 4 节固定的节点分段。

## 6　后验作用量的两点差

对任一完整场轨道 $z$ 写
$$
 S(z)=\frac{1}{2qh}\sum_{j<J}\|z_{j+1}-z_j-h b_R(z_j)\|^2,\qquad
 Z_j(z)=z_{j+1}-z_j-h b_R(z_j).
$$
$\nabla S$ 只对 $Pz_1,\ldots,Pz_J$ 求导。设 $W_d=(w_jd_j)_{1\le j\le J}$，定义
$$
 \mathcal D=q\langle W_d,\nabla S(y)-\nabla S(z)\rangle .
$$
先暂把第 0 点的变分也取为 $w_0 d_0$，记相应结果为 $\mathcal D^+$。在好事件上截帽未触发，逐步取变分给**恒等式**
$$
 \begin{aligned}
 \mathcal D^+={}& E_0+\sum_{j<J}(w_{j+1}-w_j)\langle D_j^0,d_{j+1}\rangle\\
 &-\sum_{j<J} w_j\langle Z_j(y), C_{y_j}(d_j,d_j)+c d_j^3\rangle\\
 &-\sum_{j<J} w_j\langle Z_j(z), C_{z_j}(d_j,d_j)-c d_j^3\rangle .
 \end{aligned} \tag{16}
$$
确实，$Z_j(y)-Z_j(z)=h D_j^0$，而
$b'(y_j)d_j-B_j=\Pi(C_{y_j}(d_j,d_j)+c d_j^3)$，
$B_j-b'(z_j)d_j=\Pi(C_{z_j}(d_j,d_j)-c d_j^3)$。
两端主动二次项同号，三次项异号。关键是每条轨道的噪声只乘自身的全场系数，余下的 $d_j$ 无需可预测。

第一行交叉项由 (13) 至多 $C\lambda E$。对后二行在各段用 (10) 的前缀和离散分部积分。二次型差用双线性极化，三次型差逐个槽替换，因而三次项另带一个 $\max_j\|d_j\|\le2R^{-1/2+\epsilon}$。具体地，若 $U_j$ 的前缀和为 $S_k=\sum_{i=a}^{k-1}U_i$，则
$$
 \sum_{j=a}^{b-1}w_j U_j(d_j,d_j)
 =w_{b-1} S_b(d_{b-1},d_{b-1})
 -\sum_{j=a}^{b-2}\big[w_{j+1}S_{j+1}(d_{j+1},d_{j+1})
                         -w_j S_{j+1}(d_j,d_j)\big].
$$
三次型相同。因此两行绝对值之和由 (15) 控制在
$$
 C\sqrt\ell\,(R^{-1/4+2\epsilon}+R^{-1/2+2\epsilon})
 (\ell^{-1}+R^{1/4+\epsilon})E
 \le C R^{-1/8+3\epsilon}E=o(E). \tag{17}
$$
选 $\lambda$ 充分小，$R$ 足够大，$\mathcal D^+\ge E_0-E/2$。第 0 点被固定，删掉的变分仅来自第一个网格，在好事件上其绝对值至多
$$
 w_0 \|d_0\| (h^{-1}+C R^5)(\|Z_0(y)\|+\|Z_0(z)\|)
 \le C w_0 R^{70}.
$$
先定 $\lambda$，再定 $A_0$ 使 $e^{-\lambda T}\le R^{-100}$。结合 (13) 得
$$
 \boxed{\mathcal D\ge c_2\|d_J\|^2-C R^{-30}.} \tag{18}
$$
这只对两条各自好的轨道成立，不等价于全局凸性，也没有要求两条轨道之间的线段在好集内。


## 7　后验同步耦合，不对已条件化的噪声使用鞅不等式

辅助法则下，给定连续低历史 $\mathcal L$ 和初高态 $x_0$，内部变量 $X=(x_1,\ldots,x_J)$ 的后验密度正比于 $e^{-S}$。此节的 $x_0$ 指网格初始点 $t_0=-T$，末端为 $x_J$。确实，所有节点有完整转移高斯密度。每格低路径扣去端点线性插值后是低布朗桥，和该格常漂移、端点噪声及其余节点独立，因为辅助动力学只使用左节点。初值在给定低路径后仍按 Bayes 更新，不能预先固定成同一个初值。

先取 $F$ 关于末端壳向量光滑，$\|\nabla F\|\le1$，$F(\mathcal L,0)=0$。记
$$
 A=F(\mathcal L,x_J)-E_{\mathbb Q}(F\mid\mathcal L),\qquad
 f=1+(A_+/\sqrt q)^r,\qquad r=2m_0-1,\quad m_0\ge2\text{ 为整数}.
$$
$\log f$ 仅在末端有梯度且 $\|\nabla\log f\|\le r/\sqrt q$。记 $\zeta=E_{\mathbb Q}(f\mid\mathcal L)\ge1$。定义有限联合测度，积分记作 $E_*$。低历史按 $\zeta\,d\mathbb Q_{\mathcal L}$ 取，给定它后 $y$ 取按 $f/\zeta$ 倾斜的条件后验，$z$ 取原条件后验。初高态各自按对应条件边际取，以下过程保持这两个初值固定。这样在原联合空间上，两边边际分别是 $f\,d\mathbb Q$ 和 $\zeta\,d\mathbb Q$，总质量 $M_*=E_{\mathbb Q}f$。

对给定低历史和各自初高态，内部变量可先独立取自各自条件密度。引入辅助时间 $u$，用同一标准布朗运动 $\beta$ 驱动
$$
 dX^y=(-\nabla S(y)+\nabla\log f(y))du+\sqrt2\,d\beta,
 \qquad dX^z=-\nabla S(z)du+\sqrt2\,d\beta . \tag{19}
$$
这是证明用的有限维梯度扩散，物理时间、轨道和观测协议均未改动。每个边际在 $u$ 上不变。为说明这一点，固定 $R,J$、低路径及初值后，$b_R$ 与一阶导数有界，$S$ 下界为正系数乘 $\sum\|x_{j+1}-x_j\|^2$ 减常数。固定初值使该和在无穷远二次增长。两漂移局部 Lipschitz 且至多线性增长，密度可积，$f$ 至多多项式增长。对势 $U=S$ 或 $S-\log f$，在任意大球内杀死的过程关于 $e^{-U}$ 对称。可直接将漂移 $-\nabla U$ 相对方差 2 布朗的密度写成
$$
 \exp\left\{\frac{U(X_0)-U(X_u)}2+
 \int_0^u\left(\frac12\Delta_X U-\frac14\|\nabla U\|^2\right)dv\right\}
$$
在未出球路径上成立，乘 $e^{-U(X_0)}$ 后由布朗桥反向即对称。送球半径到无穷，非爆炸保证守恒，故平稳。这里 $r\ge3$ 使势至少 $C^2$。条件密度、初值核和局部强解可取联合可测版本。

对每个 $u$，两个边际的坏事件质量都可忽略。理由为第 3、4 节对 $\mathbb Q$ 的估计，$f,\zeta$ 的所有固定阶范至多多项式，由第 3 节辅助力截帽、Jensen 及 $q^{-1}=O(R^3)$ 得。故 Cauchy 支付任意单边坏事件。即使在坏事件上，$\mathcal D$ 和 $\|d_J\|^2$ 的任意固定阶 $E_*$ 积分也仅多项式大，直接用 $J,h^{-1},b_R,b'_R$ 的多项式界和两边边际矩即可。因而 (18) 给
$$
 E_*\mathcal D\ge c_2 E_*\|d_J\|^2-C R^{-30}M_*-O(R^{-30}). \tag{20}
$$
此处没有说噪声在给定低历史后仍然独立。矩阵鞅估计只在倾斜和配对之前使用，(20) 对所有这样的耦合都成立。

对 (19) 做差，同步噪声严格消去。令 $H_u=(q/2)\sum_{j=1}^J w_j\|d_j\|^2$，由 (20) 与 Young，
$$
 \frac{d}{du} E_*H_u
 =-E_*\mathcal D+q E_*\langle d_J,\nabla_{x_J}\log f(y)\rangle
 \le -\tfrac{c_2}{2} E_*\|d_J\|^2+C_r q M_* . \tag{21}
$$
可以先用积分形式，各项可积已由边际矩保证。令 $U_0\to\infty$，固定 $R,J$ 时 $E_* H_0$ 有限而 $H_{U_0}\ge0$，故
$$
 \limsup_{U_0\to\infty}\frac1{U_0}\int_0^{U_0}E_*\|d_J\|^2du\le C_r q M_* .
$$
不需两个边际混合到平衡的速率。每个 $u$ 的边际不变给出
$$
 q^{-r/2}E_{\mathbb Q} A_+^{r+1}
 =E_{\mathbb Q}(fA)
 =E_*[F(\mathcal L,P y_J)-F(\mathcal L,P z_J)]
 \le E_*\|d_J\|.
$$
时间平均后用 Cauchy，右端至多 $C_r\sqrt q M_*$。所以
$$
 E_{\mathbb Q}(A_+/\sqrt q)^{r+1}
 \le C_r\big(1+E_{\mathbb Q}(A_+/\sqrt q)^r\big).
$$
吸收低一次幂，用 $-F$ 处理负半轴，得到辅助法则下 (2) 的全部固定阶。对一般 Lipschitz 函数在壳坐标卷积光滑概率核后减去原点值，Lipschitz 常数不增，近似误差一致趋于零，故结论相同。

## 8　回到真实法则与实际二次量

将 $E_{\mathbb Q}(F\mid\mathcal L)$ 截到 $[-R,R]$，得低历史估计量 $a(\mathcal L)$。在 $\mathcal A$ 上 $|F|\le\|P\psi_0\|\le R/2$，所以该截断不会增加误差。这里 $\psi_0$ 表示时刻 0 的真场。取辅助条件均值的任意可测版本，在未停止的路径上 (8) 排除版本差异。用 (8) 与辅助 $2p$ 阶矩，
$$
 E_{\mathbb P}(|F-a|^p 1_{\mathcal A})
 \le C(E_{\mathbb Q}|F-E_{\mathbb Q}(F\mid\mathcal L)|^{2p})^{1/2}
 \le C_p q^{p/2}.
$$
补集由径向矩和 $|a|\le R$ 支付。最后 $[F-\pi F]_p\le2[F-a]_p$，这证明了 (2)。辅助网格参数完全消失，定理指向原连续真稳态的低历史条件矩。没有把辅助后验当作真实后验。

给出三条可供后续使用的推论。

1. **空间评价。** $M$ 为任一算子范一致有界的低历史可测壳算子，则
$$
 [\,\|M\delta\|_\infty+\|D M\delta\|_\infty\,]_p\le R^{-1/2+o(1)} .
$$
各空间点的评价泛函范至多 $CR$。用 (2) 的任意高固定阶，$O(R^3)$ 个格点并界再用 Bernstein 即可。这个界只针对条件中心后的壳涨落，未断言全场没有空间尖峰。

2. **二次量的额外一幂。** $M$ 同上，固定任意小的 $\eta>0$。将 $x$ 投影到半径 $R^\eta$ 的闭二范球后做二次型，全局 Lipschitz 常数至多 $2\|M\|R^\eta$。被改动部分的任意固定阶矩可忽略，因全阶径向矩可用任意更高阶截尾。故
$$
 [\operatorname{Var}_\pi(x^*Mx)]_p\le R^{-3+o(1)},\qquad
 [\operatorname{Var}_\pi(\delta^*M\delta)]_p\le R^{-4+o(1)} . \tag{22}
$$
后式用以 $\mu$ 为平移的半径 $R^{-1/2+\eta}$ 球，对 $\delta$ 做同样处理。所需 $[\|\delta\|]_p\lesssim_p R^{-1/2}$ 由 (2) 逐坐标平方求和和 $n=O(R^2)$ 即得。结合条件 Cauchy，若实际 $W$ 二矩至多 $C J_B^2$，则对有独立有限幂下端的 $p_B$，
$$
 E\big|u\,\operatorname{Cov}_\pi(x^*Mx,W)\big|
 \le p_B J_B R^{-3/2+o(1)} .
$$
这里 $u$ 是低历史可测标记。若无下端，把 $p_B R^{o(1)}$ 改为每个固定 $k>1$ 的 $C_k p_B^{1-1/k}R^{o(1)}$。核积分同样适用。

3. **边界。** 该证明对给定符号、全低历史的同一条件分布给出方向矩，不能由此推出不同低历史间的均值协方差、相反符号的滤波器差、低历史被真实 noisy movie 替代后的条件方差，更不能推出临界稳态的质量窗。原 D-B02 的停止时刻增益还需一个滤波能量论证，不能单由 (3) 得到。相关推论见同目录 GAIN_ZH.md。

## 9　增强结论，保留原收缩率的高概率协方差上界

在相同适用域内还可将 (3) 改进为
$$
 \boxed{\pi\delta\delta^*\preceq
 \frac{q}{2\kappa}\left(1+\frac{C}{\log R}\right)I} \tag{23}
$$
除可忽略的低历史外成立。这里 $\kappa$ 是 (1) 的原收缩率，并未用减小后的 $\kappa_0$ 替代。精度只针对充分大 $R$，未给出具体有限盒的阈值。

为此将第 3–7 节的两个参数改成 $\lambda=1/\log R$，$T=(\log R)^3$。所有网格、好事件和换测度的估计原样成立，$w_0=e^{-(\log R)^2}$ 乘任意固定多项式仍可忽略。记 $\mathrm{negl}$ 为任意多项式小且与下文低事件无关的余项。先直接使用 (1) 的割线形式及 $2uv\le2\kappa u^2+v^2/(2\kappa)$，
$$
 \begin{aligned}
 \|d_J\|^2-w_0\|d_0\|^2
 &=\sum_{j<J} w_j(2h\langle d_j,B_j+D_j^0\rangle+h^2\|\dot d_j\|^2)
   +\sum_{j<J}(w_{j+1}-w_j)\|d_{j+1}\|^2\\
 &\le (2\kappa)^{-1}E_0+C(h R^{1/2+2\epsilon}+\lambda) E .
 \end{aligned}
$$
最后一行仍可借用 (13)、(14) 的非尖锐估计处理网格与权重。由 (16)、(17) 和首格修正，好轨道对上
$$
 \mathcal D\ge (1-C/\log R)E_0-\mathrm{negl}
 \ge \gamma_R\|d_J\|^2-\mathrm{negl},\qquad
 \gamma_R=2\kappa(1-C'/\log R)>0. \tag{24}
$$

给定任意低历史事件 $B$ 和 (2) 的函数 $F$，先在值域截到 $[-R,R]$ 得 $F_R$。用第 7 节的平滑逼近，可保持这个幅度与 Lipschitz 常数。取 $\theta=R^{-2}$，倾斜改为
$$
 f=1+\theta(F_R-E_{\mathbb Q}(F_R\mid\mathcal L)).
$$
此时 $\zeta=1$，$1-2/R\le f\le1+2/R$，$\|\nabla\log f\|\le\theta/(1-2/R)$。按第 7 节的同步耦合，将每个 $E_*$ 都乘 $1_B$。两边边际分别由 $2\,d\mathbb Q$ 和 $d\mathbb Q$ 支配，故坏集积分仍可忽略，常数与 $B$ 无关。记 $X_U=U^{-1}\int_0^U E_*[1_B\|d_J\|]du$，$Y_U$ 为相应的平方范平均。由 (21) 的第一行等式和 (24)，
$$
 X_U^2\le \mathbb Q(B)Y_U,\qquad
 \gamma_R Y_U\le \frac{q\theta}{1-2/R}X_U+\mathrm{negl}+E_* H_0/U .
$$
解二次不等式并令 $U\to\infty$，得 $\limsup X_U\le q\theta\mathbb Q(B)/[\gamma_R(1-2/R)]+\mathrm{negl}$。另一方面，由两边际的差，$\theta E_{\mathbb Q}[1_B\operatorname{Var}_{\mathbb Q}(F_R\mid\mathcal L)]\le X_U$。除以 $\theta$ 后仍余可忽略误差。

最后核实换测度不丢常数。由第 3 节停止规则，停下的对数似然是一个括号至多 $C T R^{-19}$ 的连续鞅加减一半括号。两方向的指数鞅尾给出，除可忽略例外外，未停止且似然比落在 $[1-C/R,1+C/R]$。因而
$\mathbb Q(B)\le(1+C/R)\mathbb P(B)+\mathrm{negl}$，并且
$$
 \begin{aligned}
 E_{\mathbb P}[1_B\operatorname{Var}_{\mathbb P}(F\mid\mathcal L)]
 &\le E_{\mathbb P}[1_B(F-E_{\mathbb Q}(F_R\mid\mathcal L))^2]\\
 &\le(1+C/R)E_{\mathbb Q}[1_B\operatorname{Var}_{\mathbb Q}(F_R\mid\mathcal L)]+\mathrm{negl}\\
 &\le \frac q{2\kappa}(1+C_1/\log R)\mathbb P(B)+\mathrm{negl}.
 \end{aligned} \tag{25}
$$
中间一步用 $|F|\le\|x\|$、径向矩和截帽支付坏集，在好事件上 $F_R=F$。此处已送光滑逼近误差到零。取 $F$ 为真实最大特征方向，$B$ 为 (23) 失败的事件，选 $C>C_1$。由 (25)，$\mathbb P(B)$ 被可忽略余项乘 $O(R^3\log R)$ 控制，故得 (23)。同一论证还对任意一项指定的 1-Lipschitz 标量给出这个高概率条件方差上界。

这条增强能在有界标记下把无条件 (5) 改成带可忽略加法误差的估计。具体地，$[\,\|\mu\|\,]_p\lesssim_p1$，并且 $P(\|\mu\|>C)$ 可忽略。后一断言可直接对第 2 节的 $\mathcal G Q$ 取 $e^{aR^3 Q}$，由于 $q=2/R^3$，小固定 $a$ 可将括号项吸收进 $-c_1\|\Pi z^3\|^2$，从而在 $Q\ge C_0$ 上漂移至多 $-aR^3 e^{aR^3 Q}$，其余处至多 $C R^3 e^{aR^3 C_0}$。递增凹截帽给 $E e^{aR^3 Q}\le C'e^{aR^3 C_0}$，再用 $\|\mu\|^4\le \pi Q$ 和条件 Jensen 即证。于是
$$
 \int k_R E[u^2m^*M^*\Sigma M m]\,dt
 \le C R^{-1} p_B^2+\mathrm{negl}, \tag{26}
$$
混合项同理。可忽略加法误差没有被并入一个可能更小的独立实测尺度。式 (23) 的常数只反映收缩下界，不能用来断言稀疏荷方向达到了等号。

## 10　复核

同目录运行 `python verify2.py`，日志为 `verify2.log`。脚本核对两端非线性符号、完整低高节点的作用量差和初端修正、保留四次耗散代数、分部积分、概率尺度和倾斜恒等式。它不能代替连续换测度、全阶概率估计或适用域证明。没有调用物理轨迹、使用确认集、修改原冻结文件或改变 Phase 03 状态。

