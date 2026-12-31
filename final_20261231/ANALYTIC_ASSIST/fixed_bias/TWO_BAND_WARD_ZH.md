# 两个真实噪声频带的时滞恒等式迫使灵敏度向较高波数迁移

原三维 M1，原球形投影，零外场，$a=.18\sqrt3$ 固定，$\beta=-\tau\in[0,.234]$。记 $V=R^3,D=1/V,\ell=1+\log V$。取单位实 Fourier 观测 $q_e=\langle e,X\rangle$，特别包括原零模。沿用 [真实投影恒等式](PROJECTED_WARD_ZH.md) 的
$$
 u_t=\partial_XP_tq_e,\quad
 H=\int_0^\infty E_\mu\|u_t\|^2dt=V\operatorname{Var}_\mu(q_e)/2,
 \qquad d^2=\frac1H\int_0^\infty E_\mu\|\nabla u_t\|^2dt .
$$

**定理。** 存在与方向、体积和质量无关的常数 $c>0$，对充分大的 R，
$$
 \boxed{\qquad d\ge c R^{-13/24}\ell^{-3}.\qquad}                 \tag{1}
$$

因此，以真实灵敏度能量加权的波数平方至少为 $c^2R^{-13/12}\ell^{-6}$。这严格加强先前的 $R^{-75/76}$ 波数下界，不需要对状态或空间的参与率作任何假设。若临界族的真实灵敏度满足 $d=O(R^{-\alpha})$、$\alpha>13/24$，它与原 M1 矛盾。这里的 d 涉及初态响应的全部物理频率，不可直接用静态场的相关长度替换。

证明的关键是用两个分离的内部频带，同时探测相同条件场、相同切向轨道的时间滞后协方差。三次势给两式完全相同的未知条件均值项，原主动漂移给不同的波数平方。消去前者后，后者不可能同时消失。纯解析与确定性代数核对，无新积分、无确认集访问。

## 1. 同一段真实转移上的平均切向场

反设沿某列大盒
$$
 A_R=R^{13/24},\qquad \ell^3 A_R d\to0 .                       \tag{2}
$$
先固定很小的 $0<h\le1/8$，所有 $o_R(1)$ 允许依赖 h，最后才使 $h\downarrow0$。$C_h$ 亦允许依赖 h，C 则一致。空间按 Haar 平均，$K=-\Delta$，$P$ 为实际尖球。$\nabla$ 是空间微分，$\partial$ 是场坐标微分。

取 $x\sim\mu$，从 x 出发使用实际扩散 $X_s$，在 $h\le s\le2h$ 上定义时间 Hilbert 空间 $\mathscr H=L^2([2h,T],dt)$ 中的向量
$$
 U_s(t)=u_{t-s}(X_s)/\sqrt H,\qquad
 m_s=E_xU_s,\qquad z_s=E_xX_s .
$$
$E$ 包含 x、真实转移，$E_x$ 只对给定 x 的转移平均。内积和绝对值在不致混淆处取 $\mathscr H$ 的。可在每盒取有限 T，使 $\int_{T-2h}^\infty E\|u_t\|^2dt\le hH$，无无穷时交换问题。由 [PROJECTED_WARD_ZH](PROJECTED_WARD_ZH.md) 第 2 节有统一 $H\ge c_0>0$，该得分论证对任意单位 Fourier 方向成立。由共同度量的有限时界，首个长度 h 的平方质量至多 $Ch$。沿用 [LEAKAGE_ZH](LEAKAGE_ZH.md) 式 (2)–(3)，对所有本段 s，
$$
\begin{gathered}
 dU_s=-Db(X_s)^* U_s ds+\sqrt{2D}\,\partial U_s dW_s,\qquad
 1-Ch\le E\|U_s\|^2\le1,\qquad E\|\nabla U_s\|^2\le d^2,\\
 E\|X_sU_s\|^2+D E\|\partial U_s\|^2\le C .
\end{gathered} \tag{3}
$$
形式上第一式的场导数是对当前场 X 的导数。有限 T 可先在场坐标截断后由真实有限维矩界取极限。

记 $\xi_s=X_s-z_s$。短时条件 Poincaré 和次高斯界给
$$
 E\|U_s-m_s\|^2\le Ch,\qquad
 \sup_{x,y}(E_x|\xi_s(y)|^p)^{1/p}\le C_p\sqrt h
$$
对任意固定 $p\ge1$ 成立。因此 $E\|m_s\|^2\ge1-Ch$，$E\|z_s m_s\|^2\le C$。后者用 $z_sm_s=E_x(X_sU_s)-E_x[\xi_s(U_s-m_s)]$。还用到 [局部内缩](../fixed_local/DILATION_ZH.md) 的确定性点值估计和 R108 的任意正时间矩，
$$
 \sup_{x,h\le s\le2h}(E_x\|X_s\|_\infty^2)^{1/2}\le C_h A_R .
$$
固定 h 即可，常数随 h 的增长不影响取极限的先后顺序。由 $m'_s=-E_x Db^*U_s$，在每个确定方向测试后用 Cauchy 得
$$
 E\|m'_s\|^2\le C_h A_R^2.                                     \tag{4}
$$
具体地，三次势用 $|E_x X_s^2 U_s|^2\le E_x X_s^2\, E_x|X_s U_s|^2$；主动项在空间分部后为 $X_s\nabla U_s$ 与 $X_sU_s$ 配确定方向的一、二阶导数，仍用条件 Cauchy。各时间分量取平方积分即得 (4)。

## 2. 任意固定内部高带的切向场导数也必须消失

令 $\Pi$ 为 $1/10\le |k|\le7/10$ 的正交投影，$M_s=\Pi U_s$。有 $E\|M_s\|^2\le100 d^2$。本节证明
$$
 D\int_h^{2h} E\|\partial M_s\|^2ds=o_R(1).                     \tag{5}
$$
仅由 $M_s$ 小不能直接得出这一步。先任选固定 $0<\epsilon<1/8$，用**另一个**长度 $\epsilon$ 的真实条件转移，在稳态下估计任意向量函数 $M(X,y)$。点值中心涨落 $Z=X(y)-P_\epsilon X(y)$（中心在初态取值）满足 $E_x\exp(c Z^2/\epsilon)\le C$，原转移 LSI 常数至多 $C\epsilon D$。熵变分用于 $|M|^2$ 给
$$
 E\|XM\|^2\le C_\epsilon A_R^2 E\|M\|^2
              + C\epsilon^2 D E\|\partial M\|^2 .
$$
这里 $E_x Z^2|M|^2\le C\epsilon E_x|M|^2+C\epsilon^2 D E_x|\partial M|^2$，中心的上界来自同一内缩定理。对 $M_s$ 用此式和 (3)，先固定 $\epsilon$ 取大盒极限再使 $\epsilon\downarrow0$，得 $E\|X_s M_s\|^2=o_R(1)$，对 s 一致。

对 $M_s$ 的平方作 Itô，漂移配对 $E\langle M_s,Db^* U_s\rangle$ 中三次项由 $X_sM_s$ 和 $X_sU_s$ 的二范数控制。主动项至多 $C\|M_s\|_{L^2}\|U_s\nabla X_s\|_{L^2}$，其中第二因子有统一界。为明确这个界，在共同度量 $G=I-.15K$ 的配方中，将 $2a\langle U\nabla X,\nabla GU\rangle$ 用 $.10\|U\nabla X\|^2/6+6a^2\|\nabla GU\|^2/.10$ 控制，仍余 $.05\|U\nabla X\|^2/6$ 与正的梯度代价。用 (3) 同样的时间积分即可。由此漂移配对为 $o_R(1)$，两端平方亦趋零，得 (5)。

## 3. 两个内部探针及条件重叠

取两个非负实偶径向 Fourier 符号 $p_1,p_2$，分别支撑于 $[.20,.30]$、$[.50,.60]$，各在固定子壳上为 1。为使空间尾估计统一，按 [MOVING_ZH](../fixed_local/MOVING_ZH.md) 第 2 节的方法，先取支撑在各壳内部的固定光滑符号，再与 $n=\lceil\ell\rceil$ 个半径 $.005/n$ 的光滑概率核卷积，预留两侧余量。定义
$$
 H_{p,s}(y)=\frac1{\sqrt{hV}}\sum_i p(k_i)e_i(y)(W_s^i-W_h^i),\qquad
 a_{p,y}=V^{-1/2}\sum_i p(k_i)e_i(y)e_i,\quad
 c_p=V^{-1}\sum_i p(k_i).
$$
这里 $k_i$ 是物理波向量，$e_i$ 是实正交 Fourier 基。也用 $Kp(k)=|k|^2p(k)$，此时 $H_{Kp,s}=K H_{p,s}$。全部 $H$ 及其前两阶空间导数的条件固定阶矩一致有界。$c_{p_1},c_{p_2}\ge c>0$。所有 $a_{p,y}$ 一致二范数有界。

实际转移给下列**带权条件协方差**。下式对两个符号及其 K 倍均成立，
$$
 E\int |m_s(y)|^2\left|
 \frac{E_x[X_s(y)H_{p,s}(y)]}{\sqrt h}-
 \sqrt2\, c_p\frac{s-h}h\right|^2dy\le Ch+o_R(1).               \tag{6}
$$

### 3.1 不带权的逐点比较

取点值单位向量 $d_y=N^{-1/2}\sum_i e_i(y)e_i$，$N=\dim P$。对 $F=\langle d_y,X\rangle$，$w_r=\partial P_{s-r}F(X_r)$，由鞅的 Itô 协方差，
$$
 \frac{E_x[X_s(y)H_{p,s}(y)]}{\sqrt h}
 =\sqrt{2N/V}\,h^{-1}\int_h^s E_x\langle a_{p,y},w_r\rangle dr .
$$
把 $w_r$ 换成 $d_y$ 就是 (6) 中主项。沿用 [热噪声重叠](../response/TRUE_ADAPTIVE_ZH.md) 第 1 节的真实向量能量，$\|w_r\|\le C$ 且
$\int_h^s E_x(\|X_rw_r\|^2+\|w_r\nabla X_r\|^2)dr\le C$。
将 $dw_r=-Db^*w_r dr+\sqrt{2D}\partial w_r dW_r$ 与 $a_{p,y}$ 配对。线性项 $O(h)$，主动项 $O(\sqrt h)$，三次势用末窗局域势
$$
 Q(y)=\int_h^{2h} E_x\|X_r a_{p,y}\|^2dr
$$
的平方根控制。另有单纯的常数界，故 (6) 中绝对值的平方逐点至多 $C[h+\min(1,Q(y))]$。

### 3.2 用真实均值向量跨越末窗

令 $n_s=\Lambda m_s$，$\Lambda$ 是在半径 .02 内为 1、支撑于半径 .05 的同类平滑符号。记卷积核 $\psi$。取
$$
 W_y(r)=|a_{p,y}(r)|^2+|\psi(y-r)|+|\nabla\psi(y-r)|+|\Delta\psi(y-r)|.
$$
它的质量一致有界，在 $d(y,r)>L_0=C_0\ell$ 外的积分至多 $CV^{-4}$。这是固定 Schwartz 核乘光滑概率核 Fourier 变换的 n 次幂再周期化，详见 [MOVING_ZH](../fixed_local/MOVING_ZH.md) 式 (5)；对不同的固定频带可增大 $C_0$。

设 $B(y)=\sup_{h\le r\le2h,\ d(y,u)\le L_0}|m_r(u)-n_r(y)|$。则
$$
 E\int B(y)^2dy\le C_h\ell^3(d^2+A_R d)=o_R(1).                \tag{7}
$$
为见此式，在半径 $2L_0$ 的球上用普通物理体积，先对 $m_r-n_r$ 作局部 $H^2$ 到连续函数估计，对 $n_r$ 减球均值后以尺度不变 $L^6$ Sobolev–Poincaré 和局部 $H^2$ 估计其振荡。如 MOVING 式 (8)，所得被积向量 g 含 $m_r-n_r$ 的零至二阶导和 $n_r$ 的一至二阶导。对时间 Hilbert 值可逐分量求和。对归一化物理空间及 x 有 $\|g\|_2\le Cd$、$\|g'\|_2\le C_h A_R$，前者用带宽及 $1-\Lambda$ 避开零模，后者用 (4)。再逐位置用 $\sup_r |g_r|^2\le|g_h|^2+2\int_h^{2h}|g_r||g'_r|dr$，最后对中心 y 平均，因子为 $C L_0^3$。即得 (7)。

令
$$
 \Phi_s(y)=1+\int W_y(r)z_s(r)^2dr,\qquad
 F_s(y)=\int W_y(r) E_x[|X_sU_s|^2+|U_s|^2+|\nabla U_s|^2](r)dr
          +\int W_y(r)D E_x|\partial U_s(r)|^2dr .
$$
由 (3) 有 $E\int F_s\le C$，并且 $Q\le C\int_h^{2h}\Phi_s ds$。将 $m'_s$ 与 $\psi(y-\cdot)$ 配对，按 (4) 的空间分部和条件 Cauchy，可得 $|n'_s|^2\le C\Phi_s F_s$。令 $w_s=(|n_s|-B)_+$，则邻域内每个位置 $r$ 都有 $w_s(y)\le|m_s(r)|$。由于逐点
$z_s^2 |m_s|^2\le C E_x[|X_sU_s|^2+D|\partial U_s|^2]$，加上核远尾及 $\|z_s\|_\infty\le C_h A_R$，对充分大的 R 有
$$
 \Phi_s w_s^2+|(w_s^2)'|\le C (|m_s(y)|^2+F_s(y)).
$$
用 $\Phi_s$ 对 $w_s^2$ 作时间平均，再用导数界控制任意时刻值相对平均的差。因 $|m_s(y)|\le w_s+2B$，得到
$$
 |m_s(y)|^2\min(1,Q)\le C B^2+C\int_h^{2h}(|m_r(y)|^2+F_r(y))dr .
$$
对 x、y 平均，结合 (7) 就证明了 (6)。这一步在时间窗上控制高势，没有把 $m_s$ 当成预知方向冻结。

## 4. 两个配对的真实时滞恒等式

下文 $\mathcal I$ 表示对 x、转移、空间与 $[h,2h]$ 均匀时间的平均。固定 $p=p_1$ 或 $p_2$，简记 $H_s=H_{p,s}$。乘积 $H_s n_s$ 的频率严格在 $\Pi$ 中，逐项真实 Itô 公式给
$$
 \mathcal I H_s\langle n_s,Db^*U_s\rangle_{\mathscr H}=o_R(1).     \tag{8}
$$
具体对 $\int H_s\langle n_s,M_s\rangle_{\mathscr H}$ 求微分。两端期望至多 $Cd$。含 $n'_s$ 的项时间平均至多 $C_h A_R d$，用条件高斯 $H_s$ 的二矩、$E\|n'_s\|^2$ 和 $E\|M_s\|^2$。交叉变差至多
$C h^{-1/2}(\mathcal I |n_s|^2)^{1/2}(D\mathcal I |\partial M_s|^2)^{1/2}$，因为 $V^{-1}\sum_i p(k_i)^2 e_i(y)^2\le C$。该项由 (5) 消失，余下的漂移即 (8)。取内积时 $P$ 和 $\Pi$ 均可移到 $H_sn_s$ 上，故此配对在计算中无需对尖球作任何非二次范数估计。

还有一个处理自适应方向的估计。对 $J_s=H_{p,s}$ 或 $H_{Kp,s}$，
$$
 \left(E\int|E_x[J_s(y)(U_s(y)-m_s(y))]|^2dy\right)^{1/2}
 \le C(d+V^{-1/2}).                                          \tag{9}
$$
在给定 x 下记 $g_i=(W_s^i-W_h^i)/\sqrt h$，$b_i(y)=E_x[g_i U_s(y)]$。$g_i$ 在概率空间中彼此正交且范数至多 1。空间 Fourier 展开后，Bessel 给
$\sum_{i,l}|\widehat b_i(l)|^2\le E_x\|U_s\|^2$，
$\sum_{i,l}|l|^2|\widehat b_i(l)|^2\le E_x\|\nabla U_s\|^2$。
目标为 $V^{-1/2}\sum_i p(k_i)e_i b_i$ 的二范数。$l=0$ 项由基正交直接得 $C V^{-1/2}(E_x\|U_s\|^2)^{1/2}$。对 $l\ne0$，把实 Fourier 函数拆成至多两个复指数。固定输出频率 k，按 $k=\pm k_i+l$ 求和，每个 l 重数有界。Cauchy 的第一因子平方至多 $C V^{-1}\sum_{0<|l|\le1}|l|^{-2}\le C$，第二因子平方是相应的 $|l|^2|\widehat b_i(l)|^2$ 之和。对输出求和并平均 x 得 (9)。特别，(2) 给 $A_R(d+V^{-1/2})\to0$。

## 5. 展开真实漂移，消去共同条件均值

写 $m=m_s,z=z_s,\xi=X_s-z_s, U=U_s, n=n_s$。式 (8) 的线性项是 $o_R(1)$，因 $H_s n$ 的频率避开零且 $M_s$ 的二矩趋零。三次势配对满足
$$
 \mathcal I H_s X_s^2\langle n,U\rangle
 =2\mathcal I z |m|^2 E_x[H_s X_s]+O(h)+o_R(1).                 \tag{10}
$$
说明各误差。先以 m 换 n，利用 $\mathcal I|X_s U|^2\le C$、
$E_x[H_s^2 X_s^2]\le C_h A_R^2$ 及 $\mathcal I|m-n|^2\le Cd^2$，代价 $C_h A_R d$。展开 $X_s=z+\xi$。含 $z^2$ 的项由 $E_xH_s=0$、(9)、$\mathcal I z^2|m|^2\le C$ 和 $\|z\|_\infty\le C_h A_R$ 得 $o_R(1)$。$2z\xi$ 乘 $U-m$ 的项至多 $Ch$，因为 $E_x H_s^2\xi^2\le Ch$ 且 $\mathcal I |U-m|^2\le Ch$。$\xi^2$ 项同理由 $E_x H_s^2\xi^4\le Ch^2$ 控制。余下即 (10)。

主动项含投影时先将投影移至测试方向。空间分部两次给
$$
\begin{aligned}
 &-2a\mathcal I H_s\langle n,\operatorname{div}(U\nabla X_s)\rangle \\
 &\quad=-2a\mathcal I X_s\,[\nabla (H_s n):\nabla U+\langle\Delta(H_s n),U\rangle]\\
 &\quad=2a\mathcal I |m|^2 E_x[H_{Kp,s} X_s]+O(h)+o_R(1).
\end{aligned}                                                  \tag{11}
$$
含 $\nabla U$ 的项以 $\mathcal I|\nabla U|^2\le d^2$ 及 $E_x[X_s^2 |\nabla^j H_s|^2]\le C_h A_R^2$ 控制。含 $\nabla n$ 或 $\Delta n$ 与 U 的配对用 $X_s U$ 的二范数及这些导数的 $O(d)$ 二范数。主项 $2a H_{Kp,s}X_s\langle n,U\rangle$ 中先将 n 换 m，再用 (9) 对付 $z(U-m)$，用条件二矩对付 $\xi(U-m)$，即得末式。

现在令
$$
 b_s=(s-h)/h,\qquad
 Q_0=\mathcal I b_s |m_s|^2,\qquad
 Q_1=\mathcal I b_s z_s|m_s|^2 .
$$
这两个量不依赖选择的探针 p，且 $Q_0\ge(1-Ch)/2$。把 (6) 用于 (10)、(11)，由 $\mathcal I z_s^2|m_s|^2\le C$，相应误差至多 $Ch+o_R(1)$。代入 (8)，除以 $\sqrt{2h}\, c_p$ 得
$$
 \left| -Q_1/3+2a\frac{c_{Kp}}{c_p}Q_0\right|
 \le C\sqrt h+o_R(1) .                                      \tag{12}
$$
两个频带的 $c_{Kp}/c_p$ 是其物理波数平方的加权平均。差至少 $.50^2-.30^2=.16$。两个 (12) 相减，先取大盒极限，再使 h 趋零，将要求 $2a\cdot .16/2\le0$。实际 $a=.18\sqrt3>0$，矛盾，证明 (1)。

**含义。** 这是非零主动作用下的直接迁移限制，未假设符号、冻结微观状态或用独立平衡测度代替真实条件路径。未给出体积一致的正波数下界，未排除固定偏置中心的原场临界性。配套 `check_two_band_ward.py` 只验证所用代数、指数和频带位置。
