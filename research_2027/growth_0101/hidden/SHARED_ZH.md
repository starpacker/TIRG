# 第二深点的同帧二阶割线与隐藏方差

取原 M1、固定驱动 $a=.18\sqrt3$、$\beta=.234$，只删零模。
在[时间位移](../analysis/SPEED_ZH.md)的记号下，任取充分大而固定的 $T$，
有无条件界
$$
 \boxed{\qquad
 H+\Delta_{\{0\}}\le C V^{20/23} U_T^{3/23},\qquad
 U_T=\frac VT\int_0^T E(q_t-q_0)^2dt .
 \qquad}                                                         \tag{1}
$$
因而只要固定时间位移均方趋零，就有 $H+\Delta_{\{0\}}=o(V)$。
这里不对总方差作小量假设。第一点已有更强的线性控制。
第二点的一阶同帧割线允许过零，本篇在其退化区域直接证明二阶割线有严格正号。

## 1. 低总能量时的两项非线性热约束

写
$$
 Y=X-q,\quad A=\|Y\|^2,\quad Z=A+q^2,\quad G=\|\nabla Y\|^2,
 \quad C_3=\int Y^3,\quad Q_Y=\int Y^4,\quad B_2=(P-L)Y^2,
 \quad C_K=\langle Y^2,KY\rangle.
$$
$P$ 为原球，$L$ 为零模投影。任取固定 $\epsilon>0$。充分大盒中，除去
至多 $C_\epsilon e^{-c_\epsilon\sqrt V}$ 的事件，在 $Z\le1.42$ 处同时有
$$
 G\ge .395,\quad A\ge .84,\quad
 C_3^2\le (A-.84)\|B_2\|^2+\epsilon,\qquad
 C_K^2\le (Q_Y-A^2)(G-.395)+\epsilon.                                \tag{2}
$$
这两项的得分来自同一真实终点。证明如下。

从任意确定初态跑足够长但固定的真实时长。取末时 $0$，
用小写 $z,g,Q$ 表示每个时刻的 $E Z,E G,E\int X^4$。
按[单帧热幅证明](../phases/FRAME_ZH.md)第 1、2 节，足够晚时段有
$z\le7.25,g\le1.22,Q\le135$。该文的能量导数式给 $z'\ge-35$。
当 $z(0)\le1.45$，终端平移成本中可对 $z(-s)$ 使用
$\min(7.25,1.45+35s)$。以每半径壳常数 $\omega,d$ 实施该文的指数移位，
只取非零模。记 $U=D\sum_i d_i\xi_i e_i$ 为终端得分场，
$k_i$ 为 $K$ 的本征值。对每个完整精确半径壳，
归一化得分二矩的壳平均至多
$$
 I(k)=\frac{(\omega+9k-\beta)^2+(\omega+9k-\beta)z_\omega/3+
                    135/36+4a^2 k\cdot1.22/3}{4\omega},\qquad
 z_\omega=1.45+\frac{35}{2\omega}
                    (1-e^{-2\omega(7.25-1.45)/35})
$$
加可由固定长等待控制的任意小误差。这里 $k$ 是波矢模长平方。
由 $E\langle Y,U\rangle=D\sum_i d_i$ 及其带 $K$ 版本，按
[有理检查](check_shared.py) 的 256 壳积分和严格余量，
$$
 E\|Y-U\|^2\le E A-.85,\qquad
 E\|\nabla(Y-U)\|^2\le E G-.399 .                                   \tag{3}
$$
确实脚本对 $2d-d^2I$ 及 $k(2d-d^2I)$ 的半径积分下界分别为
$.850605,.399459$。只扣除了零模，不改变极限积分。
脚本使用 $e^{-u}\ge(1-u/64)^{64}$ 及有理向外舍入。

对 $Y^2$ 做终端分部，因每个壳的基平方和是常数且 $\int Y=0$，
$$
 E\langle U,Y^2\rangle=E\langle KU,Y^2\rangle=0.
$$
在第一个配对中用 $B_2$ 代替 $Y^2$ 合法。由 Cauchy 和 (3)，
$$
 (E C_3)^2\le(E A-.85) E\|B_2\|^2,\qquad
 (E C_K)^2\le E(Q_Y-A^2)(E G-.399).
$$
第二式用 $\|K(Y-U)\|^2\le\|\nabla(Y-U)\|^2$。

这些均为确定初态下的期望式，转到同一单帧时不需要得分场本身浓缩。
确实真流的一阶共同度量界使末态对 Brownian 路径的
Cameron–Martin Lipschitz 常数在空间二范数上为 $C_T/\sqrt V$，
在四范数上为 $C_T V^{-1/4}$，后者由带限 Bernstein 得到。
末态四范数均值一致有界。以上用到的所有末态标量在四范数球上
对四范数一致 Lipschitz，包括 $\|B_2\|^2$，只需球投影的二范数收缩。
取固定充分大四范数球，用 Lipschitz 延拓和 Gaussian 浓缩，
球外由四范数自身的浓缩及矩界控制，故各量以任意固定精度同时接近期望，
例外至多 $C_\epsilon e^{-c_\epsilon\sqrt V}$。
若 $z(0)>1.45$，事件 $Z\le1.42$ 自己已是例外量级。
最后混合初态得到 (2)。

## 2. 共享非零模时，两个导数不能同时退化

令 $q_1>q_2\ge.02$ 共享 $Y$，$X_i=q_i+Y$，$r=q_1-q_2$，
$m=(q_1+q_2)/2$，$\bar q^2=(q_1^2+q_2^2)/2$。
写 $f_i=b_q(X_i)$，$d_i=\mathcal L b_q(X_i)$，
$n_V=D\operatorname{tr}P\to n=4\pi/3$，
$$
 \lambda=A/6-\beta+(q_1^2+q_1q_2+q_2^2)/18,\qquad
 W=-(B_2+2mY)/6.
$$
则 $f_1-f_2=-r\lambda$，两个高场漂移差为 $r W$。
对 $f(q,Y)=\beta q-(q^3+3qA+C_3)/18+aG$ 取完整生成元，
两点差除以 $r$，得到
$$
 \frac{d_1-d_2}{r}
 =-(\beta-Z_1/6)\lambda-\frac{m f_2}3
   +\|W\|^2+2a\langle KY,W\rangle
   -\frac13\big[\langle Y,\bar b_Y\rangle+n_V\big],                   \tag{4}
$$
其中 $\bar b_Y$ 是两份高场漂移的算术平均。主动项对 $q$ 不变，
但在 $\partial_Y f$ 中保留 $2a KY$。热迹差是 $-n_V/3$。
由 $Y$ 自身在球内，
$$
 \langle Y,\bar b_Y\rangle
   =-9G+\beta A-(Q_Y+3m C_3+3\bar q^2 A)/18+a C_K/2 .
$$

在两份 $\int X_i^4$ 受固定大常数控制的事件上，存在固定 $\eta>0$，
使只要 $|\lambda|,|f_2|\le\eta$ 且 (2) 成立（取固定充分小 $\epsilon$），就有
$$
                       (d_1-d_2)/r\ge .03 .                         \tag{5}
$$
为避免舍入，令 $\eta,\epsilon\downarrow0$ 与 $V\to\infty$，用反证法取
全部有界标量的子列极限。$Z_2=A+q_2^2\le 6(\beta+\lambda)$，所以小参数时
确可用 (2)。极限有 $A\le1.404$，$G\ge .395$，
$$
 C_3=18aG+q_1q_2(q_1+q_2)\ge18aG .
$$
由 (2) 的第一项非线性约束，$A>.84$。把 (4) 乘 3，除去趋零的两项，余下为
$$
 9G-n-\beta A+Q_Y/18+\|B_2\|^2/12
      +m C_3/2+(\bar q^2/6+m^2/3)A-2amG-3a C_K/2 .
$$
含 $m$ 的项合计非负。写 $R=Q_Y-A^2\ge\|B_2\|^2$，
由 $|C_K|\le\sqrt{R(G-.395)}$，
$3a|C_K|/2\le9(G-.395)+(3a/2)^2R/36$。
整体下界因而至少
$$
 9\cdot.395-n-\beta\cdot1.42+
 .132\frac{(5.6\cdot.395)^2}{1.42-.84}>.14.
$$
这里 $1/18+1/12-(3a/2)^2/36>.132$。
严格余量即给出 (5)，不要求 $r$ 的极限非零。

## 3. 由时间模回到真实条件方差

在同一 $Y$ 上条件独立抽取两份零模，故两份边缘都是真稳态。
由[正偏置](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)，
任意确定初态的充分长固定未来窗内零模平均期望超过 $.04$。
设 $u=U_T/V$，则条件 Jensen 给 $\Pr(q<.02)\le Cu$。
在四矩良态上，$q_i$ 有界。二者均不低于 $.02$ 时重新排序，
若 $|\lambda|\ge\eta$，用 $r^2\le C|f_1-f_2|^2$。
若 $|f_2|\ge\eta$，用 $r^2\le C f_2^2$。其余用 (5)。
两份边缘的尾部由势能指数尾和 Cauchy 控制。因此
$$
        H/V\le C\big(u+E b_q^2+E|\mathcal L b_q|^2+e^{-c\sqrt V}\big). \tag{6}
$$
这是对原条件方差的无权上界，没有以 $P$ 替代缺失项。

按 [METRIC_ZH.md](METRIC_ZH.md) 的同一证明，
$E|\mathcal L b_q(X_t)-\mathcal L b_q(X_0)|^2\le Ct^{3/5}$，
因为 $b_q$ 的梯度差和热迹差满足 [TIME_ZH.md](TIME_ZH.md) 第 3 节的
同一估计，只需将 $m+Y$ 换成完整 $X$。
记 $P_t$ 为原半群。对固定小 $h$ 用 [SPEED_ZH.md](../analysis/SPEED_ZH.md)
的 $\|P_t q-q\|_2\le C\sqrt u$（$0\le t\le T/2$），及
$$
 P_{2h}q-2P_h q+q=\int_0^h\int_0^h P_{r+s}\mathcal L b_q\,drds .
$$
由条件 Jensen 与时间模，
$\|\mathcal L b_q\|_2\le C(\sqrt u/h^2+h^{3/10})$。
取 $h=\min(1/2,T/4,u^{5/23})$，得
$E|\mathcal L b_q|^2\le C u^{3/23}$。由一阶差分
$\|b_q\|_2\le C\sqrt u/h+h\|\mathcal L b_q\|_2$，
同样有 $E b_q^2\le C u^{3/23}$。由于 $c/V\le u\le C$，
(6) 给出 $H\le CVu^{3/23}$。
最后用完整原始方向增量上界即得 (1)。
