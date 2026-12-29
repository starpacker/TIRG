# D-B06　负质量下用时间窗排除功率亏损通道

**原 M1 在 $-.21\le\tau\le0$ 的真实稳态中，若零模磁化率发散，单个纯非零模源 $H_m$ 的滤波功率就必须与零模方差同阶。** 因而可在这个窗口排除 $\chi\to\infty$ 与 $\mathcal P(\delta H_m)=o(S)$ 同时发生。上轮同一单源判据仅到 $-.115$。没有使用零模标准化形状、功率自平均或时间混合假设。

## 1　记号与命题

沿用 r4/root/RETURN_ZH.md、r4/conditional/CONDITIONAL_ZH.md 和其上游真实连续扩散。$V=R^3$，空间平均归一，$D=\nabla/R$，实球投影含零模，$a=.18\sqrt3$，$s=9t_{\rm phys}$，$\tau=r_{\rm bare}/9$，无补偿场。

$$
 d\psi=b\,ds+\sqrt{2/V}\,dB,\qquad
 b=9D^2\psi-\tau\psi-\Pi\psi^3/18+a\Pi|D\psi|^2 .
$$

写 $q=\int\psi,\ \eta=\psi-q,\ m=Eq,\ W=q-m,\ S=EW^2,\ \chi=VS$，
$$
 A=\int\eta^2,\quad G=\int|D\psi|^2,\quad Q=\int\psi^4,\quad Z=\int\psi^2,\qquad
 H_m=aG-\int\eta^3/18-mA/6 .
$$
$\delta$ 表示减真实稳态期望，$U(s)=\int_0^\infty e^{-u}\delta H_m(s-u)\,du$，$\mathcal P(\delta H_m)=EU^2$。负驱动取反场等价。

**定理。** 在上述质量窗，充分大 $R$ 时存在与盒无关的 $c,C>0$ 满足
$$
 c\chi\le 1+V\mathcal P(\delta H_m)\le C\chi . \tag{1}
$$
证明不使用五帧电影或确认集，常数未优化。关键是将恢复力的下端建立在每条典型长窗上，允许单个时刻恢复力变号。

## 2　长窗下尾

定义
$$
 J_0=\tau+A/6+q^2/24,\qquad
 K=\tau+A/6+(q^2+qm+m^2)/18
   =J_0+(m+q/2)^2/18 .
$$
下证存在足够大的固定 $T$，对所有充分大 $V$ 有
$$
 \Pr\{\overline{J_0}\le .001\}\le V^{-8},\qquad
 \bar f=T^{-1}\int_0^T f(t)\,dt . \tag{2}
$$
这里 $T$ 先选定再令 $V$ 大。相同证明可对任意固定多项式尾阶重选 $T$。

反设有任意大整数 $T$，各自有任意大的 $V$ 违反 (2)。在 $[.001,.0019]$ 均分 24 段。由概率比连乘，某相邻端点 $r_1<r_2$ 满足
$$
 \Pr(\overline{J_0}\le r_2)\le V^{1/3}\Pr(\overline{J_0}\le r_1).
$$
取 $w=w(\overline{J_0})$ 为非负光滑截断，左端以下为一，右端以上为零，导数一致有界。置
$$
 E_*f=E[w\bar f]/Ew,\qquad \langle f\rangle=E_*\int f .
$$
先对固定 $T$ 令 $V\to\infty$，再令 $T\to\infty$，各步取子列。以下对该极限的标量用同一符号。外部 $m$ 始终是原稳态均值，另记 $\mu=E_*q$。

沿用 r4/conditional 第 3–4 节对任意固定时间窗的路径估计。除任意逆幂小事件外，$Z,Q$ 和 $\|b\|_2$ 一致有界，$\|\psi\|_\infty=O(V^{1/4-\epsilon})$，$\epsilon>0$。常数可取固定单位窗常数再作有限并集。坏事件上固定阶矩最多按 $V$ 的幂增长。由于 $Ew\ge V^{-8}$，仍可忽略这些坏事件。在 $q,Z$ 的积分方程中，端点除以 $T$ 后为 $O(1/T)$，对应鞅在上述好域停止后固定阶概率范为 $O_T(V^{-1/2})$。取足够高阶矩后即使乘权归一也趋零。无须对非适应的 $w$ 使用鞅零均值。故极限中两个方程都保留。写
$$
 z=E_* Z,\quad g=E_*G,\quad Y=E_*Q-z^2,\quad \Lambda=\tau+z/6,\quad n=\lim\#B_R/V .
$$
得到
$$
 \langle\psi^3\rangle=18ag-18\tau\mu,\quad
 Y=18n-18\tau z-z^2-162g+9a\langle(\psi^2-z)(-D^2\psi)\rangle . \tag{3}
$$

## 3　在有权路径上提取得分

此处不能直接将稳态 Fisher 界代入条件分布。只使用布朗运动分部积分。对每个 $t\in[0,T]$、每个非零实模 $e_i$ 选长度 $L$ 的过去控制，$h_i=9|k_i/R|^2$。按固定有限个径向层选光滑递增 $\theta_i$，$\theta_i(-L)=0,\theta_i(0)=1$。在 $t-L\le u\le t$ 定义
$$
 T_u e_i=\theta_i'(u-t)e_i-\theta_i(u-t)b'(\psi_u)e_i,\qquad
 {\sf S}_i(t)=2^{-1/2}\int_{t-L}^t(T_u e_i)\cdot dB_u .
$$
时刻 $t$ 的场变分为 $e_i/\sqrt V$，之前是 $\theta_i e_i/\sqrt V$，之后按线性化动力学传播。对整组方向，变分矩阵的算子范至多 $C_{T,L}/\sqrt V$。理由是上游 FIXED_MASS_ZH 第 2 节带限乘积引理给
$|\int v D\psi\cdot Dv|\le C\|\psi v\|_2\|v\|_2$，吸收到负项 $-\|\psi v\|_2^2/6$ 后 $\langle v,b'v\rangle\le C\|v\|_2^2$。这里只用有限时间有界性。

记 $\partial_i^{\rm path}$ 为此路径变分。因 $J_0$ 为二次型，好事件上
$$
 \|(\partial_i^{\rm path} w)_i\|_{\ell^2}
 \le C_{T,L} V^{-1/2}1_{\bar J_0\le r_2}.
$$
取任意有界径向系数 $\beta_i$，$f_i=\int e_i\psi$ 或 $\int e_i\psi^2$。对 $wf_i$ 应用适应控制分部积分，乘 $\beta_i/\sqrt V$ 求和。由 $\|f\|_{\ell^2}\le\sqrt Z+\sqrt Q$，权重导数项归一后至多 $C_{T,L} V^{-2/3}+o(1)$。因此
$$
 E_*\sum_{i\ne0}\beta_i f_i {\sf S}_i/\sqrt V
 =E_*\sum_{i\ne0}\beta_i\partial_i f_i/V+o(1). \tag{4}
$$
右边 $\partial_i$ 是终点坐标导数，两个选择分别给 $1$ 和 $2\int e_i^2\psi$。同半径全体正余弦平方和为常数，故后者求和后只余 $2\mu$ 倍的迹。

沿用 r4/conditional 第 4.2 节的 Itô 平方估计，任意有界径向非负权 $M_i$ 下
$$
 E_*\frac1V\sum M_i{\sf S}_i^2
 \le E_*\frac1{2V}\int_{t-L}^t\sum M_i\|T_u e_i\|^2du+o(1). \tag{5}
$$
确切地说，固定 $t$ 时停止后的平方鞅误差任意固定阶概率范为 $O_{T,L}(V^{-\epsilon'})$，因为控制矩阵的 Hilbert–Schmidt 范为 $O(\sqrt V)$，算子范为 $O(V^{1/2-\epsilon'})$。取阶数大于 $8/\epsilon'$，Hölder 后可支付 $Ew$。再对 $t$ 积分，无须把 $w$ 放入随机积分。全段同半径平均给
$$
 \overline{\langle e_i,-b'e_i\rangle}_{\rm shell}=h_i+\tau+Z/6,\qquad
 \overline{\|b'e_i\|^2}_{\rm shell}\le
 (h_i+\tau)^2+(h_i+\tau)Z/3+Q/36+.0144h_iG .
$$
将平移后的时间积分换回 $[0,T]$ 只损失 $O_L(1/T)$，保持同一权重不平移。取两重极限后，令 $h$ 表示层内动能。上式右侧平均分别成为 $h+\Lambda$ 和
$B=(h+\Lambda)^2+Y/36+.0144h g$。取
$\theta(u)=\sinh(\sqrt B(u+L))/\sinh(\sqrt B L)$，$B=0$ 取线性。分层逼近该连续选择，对固定 $L$ 先令层宽趋零，再令 $L\to\infty$。每模平方预算上端为
$$
 c(h)=\tfrac12(h+\Lambda+\sqrt B), \tag{6}
$$
因 $\int_{-L}^0(\theta'^2+B\theta^2)=\sqrt B\coth(L\sqrt B)$，收敛误差至多 $1/L$。仅需对固定有界的 $\beta$ 应用 (4)–(5)，故这些极限可逐次取。

## 4　闭合与精确算术

给定任意正的有界分段常数上包 $c_+\ge c$ 且下端严格正，置 $\beta=1/c_+$，$U_*=\sum e_i\beta_i{\sf S}_i/\sqrt V$，
$$
 j=\lim V^{-1}\sum_{i\ne0}\beta_i,\qquad
 b_*=\lim V^{-1}\sum_{i\ne0}\beta_i h_i/9 .
$$
由 (4)–(6)，$\langle\eta U_*\rangle=j,\ \langle U_*^2\rangle\le j,\ \langle(\psi^2-z)U_*\rangle=2\mu j$。梯度加权相同，$j$ 换成 $b_*$，第三个式子将 $U_*$ 换成 $-D^2 U_*$。这些均指混合矩极限，可取子列，无需构造极限场。于是 $X=E_* A\ge j,\ g\ge b_*$。置 $d=z-j$，用 $\psi-\mu-U_*$ 的平方至多 $d-\mu^2$ 与梯度平方至多 $g-b_*$ 代入 (3)，得
$$
 (18ag)^2\le d[Y+4(9\Lambda-d)^2],\qquad
 (1-a^2/8)Y\le18n-18\tau z-z^2-(162-18a\mu)b_* . \tag{7}
$$
第一式用 $\sqrt{(d-\mu^2)Y}+2\mu(9\Lambda-d)$ 再作二维 Cauchy。第二式用带限及 $-162r+9a\sqrt{Yr}\le a^2Y/8$，其中 $r=g-b_*$。

同目录 check.py 按 r4/conditional 第 5 节的有理数包围，采用 (6) 的 $.0144$。对 $\tau\ge-t$，若 $\Lambda\le l$，则 $z\le Z_+=6(t+l)$，$g\le g_+=(4.189+t^2/[4(1/18-a^2/16)])/8$，后者直接由径向式 (3) 的 Young 界得出。由 $j=b_*=0$ 起，重复五次
$$
 u=\min(9t,Z_+),\quad
 Y_+=\frac{18(4.189)+18tu-u^2-(162-5.613\sqrt{Z_+-j})b_*}{1-.01215}.
$$
用 $(l,Y_+,g_+)$ 代入 (6)，以每层最大 $h$ 作上包，体积下包用 $\pi>3.14159$，梯度用层最小 $h/9$，更新 $j,b_*$ 的下端。这里 (6) 对 $h+\Lambda$ 单调。每次向下舍入 $j,b_*$ 合法。式 (7) 中 $d$ 取实际迹对应值，最后以 $d\le D_+=Z_+-j_{\rm lower}$，$9\Lambda-d\le9l-d$，$d-9\Lambda\le9t-1.5j_{\rm lower}-d/2$ 上包。对两个线性式 $A-Bd$，$d[Y_++4(A-Bd)^2]$ 单调，因脚本检查 $Y_+\ge4A^2/3$。取 $t=.21,l=.09$，式 (7) 首式左下端减右上端大于 $.504$。故 $\Lambda>.09$。

最后分段包围 $\Lambda\in[.09,.7]$，每段用右端计算 $j$ 下端，左端计算
$$
 E_* J_0=\tfrac34\tau+\Lambda/4+X/8
 \ge -3t/4+\Lambda/4+j/8>.002 .
$$
最小下端向下取六位为 $.002707$，$\Lambda>.7$ 时直接取 $X\ge0$。这与截断支撑 $E_* J_0\le.0019$ 矛盾，(2) 得证。

## 5　消掉未知中心化常数

写 $Y_0=W-U$，$b_c=E(KW)$。实际方程为
$$
 dY_0=[-K Y_0+b_c+(1-K)U]ds+\sqrt{2/V}\,dB_0 .
$$
在 (2) 的固定时间窗作变常数，
$$
 Y_0(T)=M Y_0(0)+b_c I+R_T,\quad M=e^{-\int_0^T K},\qquad
 I=\int_0^T e^{-\int_s^T K}\,ds .
$$
因 $K\ge-.21$，$M,I$ 一致有界，$EI\ge c_T>0$ 由 Jensen 和 $EK$ 有界得到。好域上 $K$ 有界，坏域用一致高矩，故
$\|R_T\|_2\le C_T(\|U\|_2+V^{-1/2})$。噪声项不能直接对未来核作 Itô 等距。以过去适应积分因子解方程后分部积分，噪声卷积绝对值至多
$\sqrt{2/V}\sup_{[0,T]}|B_0|[1+e^{.21T}\int_0^T |K|ds]$，满足所需界。

由 (2)，$M\le\rho=e^{-.001T}<1$ 除概率 $V^{-8}$ 的事件。又 $Y_0$ 一致四矩有界。若 $b_c\ge0$，取负部，用稳态性得
$$
 (1-\rho)\|(Y_0)_-\|_2\le \|R_T\|_2+O_T(V^{-2}).
$$
若 $b_c<0$ 改取正部。因 $EY_0=0$，两种情况下 $E|Y_0|\le C_T(\|U\|_2+V^{-1/2})$。变常数式取期望并用 $EI\ge c_T$ 得相同的 $|b_c|$ 界。代回全式取二范并再吸收 $\rho\|Y_0\|_2$，得 $\sqrt S\le C_T(\|U\|_2+V^{-1/2})$。另一方向由 $dW=[-\delta(KW)+\delta H_m]ds+\sqrt{2/V}dB_0$ 作单位指数卷积，结合 r4/root/RETURN_ZH 第 1 节的 $\|KW\|_2\lesssim\sqrt S$ 与 $S\gtrsim1/V$ 得到。(1) 证毕。

## 6　若零模功率向零频集中，有号交叉谱也有下端

以下只再假定沿候选序列 $\chi\to\infty$，且有 $\Omega_R\downarrow0$ 使
$$
 \nu_W(\{|\omega|>\Omega_R\})=o(S). \tag{8}
$$
这里为两侧角频率，谱质量为方差。此条件等价于归一化谱弱收敛到零点单位质量，也可由任意固定时差的归一化自相关趋于一推出。只给出一段 $e^{-1}$ 平台不足以推出 (8)。

令 $P$ 为稳态双侧时间平移在 $[-\Omega_R,\Omega_R]$ 的正交谱投影，则
$$
 \liminf\frac{\operatorname{Re} E[(PW)^*P\delta H_m]}S\ge .001,\qquad
 \liminf\frac{\nu_{H_m}([-\Omega_R,\Omega_R])}{S}\ge10^{-6}. \tag{9}
$$
无需假设 $A$ 自平均、零模峰度有界或 $S\to0$。证明先用 (8) 得对 (2) 的固定窗有
$\sup_{0\le t\le T}\|W(t)-W(0)\|_2=o(\sqrt S)$。因 $K$ 在好域一致有界且坏域任意逆幂小，
$$
 E[K W^2]=E[W(0)^2\bar K]+o(S)\ge .001 S-o(S).
$$
末步用 (2)、$K\ge-.21$、四矩有界和 $S\gtrsim V^{-1}$。又 $\|KW\|_2\lesssim\sqrt S$，因此
$E[(PW)^*P\delta(KW)]=E[KW^2]+o(S)$。把原方程投影到同一频带。时间导数项与 $PW$ 的配对实部为零。白噪声项投影后二范为 $\sqrt{2\Omega_R/(\pi V)}$，与 $PW$ 配对至多 $o(S)$。这里可先将方程对光滑时间核作卷积，再用频率端点取值为一、支撑略扩大的光滑乘子逼近闭区间指示函数。白噪声平方由确定性卷积的 Itô 等距给出，未宣称噪声与零模独立。于是得到 (9) 首式，第二式由 Cauchy 直接推出。

本证书没有证明 $V\mathcal P(\delta H_m)$ 有界或发散。它也未控制首壳差、五帧 KL 或抽样、截断、初态、步长误差。零模判据无法直接判定原二阶矩长度的发散，更不能据此重开 Phase 03 或放行 Gate D。
