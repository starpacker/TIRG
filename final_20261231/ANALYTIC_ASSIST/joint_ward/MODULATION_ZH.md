# 任意长波的同波响应、相位及真实预测约束

**完整的长波易感度与响应检验可以离开零模。** 对物理波数趋于零的任意 Fourier 模，外场和主动系数的同波调制在全频满足有号联合下界。修正只需在能量项系数中增加 $C|k|^2$。因而原零模的两个深负质量极限门槛 $4.16$ 和 $8.36$ 同时适用于这些模式。下界保留原尖球的边界代价。

原 M1、固定 $a=.18\sqrt3$、零外场、$D=1/V$。本篇的非零模主动线性读出为扰动向量 $P(e|\nabla X|^2)$，其中 e 为相同的实单位 Fourier 波，$P$ 是原物理半径 1 投影。这是原真稳态上的响应泛函。全局常量参数的扰动在非零模式下一阶均值响应因平移而为零，两项应严格区分。

## 1　结论

采用[两次平移的全质量证书](../joint_flow/CENTERED_ZH.md)的任一适用行及常数 $c,\omega,h,\ell$，其中 $c=.0105+B_*\omega$。本篇用 $\omega$ 表示耗散系数，时间频率记 $\zeta$。令 $k$ 为保留的物理波矢，$\delta=|k|,\ e_k(x)=\exp(i k\cdot x)$。空间归一化，$K=-\Delta,\ s=1/4,\ M=I-sK,\ m_k=1-s\delta^2$，$\mathcal A=L+Db^*$。对任意复值保留向量场 v 记
$$
\begin{aligned}
 F&=E\int \bar e_k v,\qquad A=E\int\bar e_k|\nabla X|^2 v,\qquad N^2=E\|v\|^2,\\
 H_k&=-E\int\bar e_k\mathcal A v,\qquad Q(v)=-\Re E\langle Mv,\mathcal A v\rangle .
\end{aligned}
$$
先取多项式增长的光滑场和导数；极限按固定盒的能量收敛。存在与盒长和质量无关的 $C_1<\infty,\delta_0>0$，所有充分大盒、全部 $\delta\le\delta_0$ 有
$$
 \boxed{\quad
 \Re(\bar F A)\ge
 c|F|^2-(\omega+C_1\delta^2)N^2+
 (h+\ell/2)\Re(\bar F H_k)-(\ell/2)Q(v).
 \quad}                                                      \tag{1}
$$
$C_1,\delta_0$ 只给存在性，未估其最优值或最小适用盒长。

为明确物理含义，取 $q_k=\int e_k X,\ \chi_k=V E|q_k-Eq_k|^2,\ u_t=\partial P_t q_k$。用下标 t 表示对 $v=u_t$ 求 $F,A,N$。帽为真实单侧 Fourier 变换，$S_k$ 是归一化前的双侧协方差谱，即 $\int S_k\,d\zeta/(2\pi)=\chi_k/V$。令
$$
 h_k=h+\ell(1-m_k)/2,\qquad \omega_k=\omega+C_1\delta^2.
$$
在减小 $\delta_0$ 后 $h_k<0$。对任意 $T\ge0$ 和实 $\zeta$ 有
$$
\begin{aligned}
 \int_0^T F_t A_t\,dt&\ge
    c\int_0^T F_t^2dt-\omega_k\int_0^T N_t^2dt+h_k/2,\\
 \Re(\overline{\widehat F}\widehat A)&\ge
    c|\widehat F|^2-\omega_k V S_k(\zeta)/2+h_k\Re\widehat F .
\end{aligned}                                                 \tag{2}
$$
$F_t,A_t$ 由反射对称为实。对 $k\ne0$，$e=\sqrt2\cos(k\cdot x)$ 或 $\sqrt2\sin(k\cdot x)$ 的实读出及同相扰动给相同数值。因为真稳态和动力学平移不变，不同输入波矢在稳态响应配对和二范数中正交。复指数 $e_k,e_{-k}$ 的两个对角元由反射相同，故归一化实读出不增加因子 2。亦有 $E u_t=F_t e_k$。对同一质量任意多个 $\delta\le r\le\delta_0$ 的波，(2) 可按非负权逐模相加，以 $\omega+C_1r^2$ 统一支付所有能量项，不引入模式个数损失。

对 $\delta\to0$，包括恒取零，$\liminf c/\omega_k$ 在全质量窗至少为 $4.16$，在 $0\le\beta\le .15625$ 至少为 $8.36$。其中 $.15625$ 选以上端点为 $.15625$ 的行。若 $\chi_k\to\infty$，且 $\limsup\int_0^\infty F_t A_tdt/\chi_k\le0$，脉冲灵敏度随状态变化的时间积分能量比例下极限由此至少为 $75.96\%,88.03\%$。若 $|\widehat F|\to\infty$ 且 $\limsup\Re(\widehat A/\widehat F)\le0$，则
$$
 \liminf \frac{V S_k(\zeta)}{2|\widehat F|^2}
 \ \ge\ 4.16\quad\text{或}\quad 8.36 .
$$
$\zeta=0$ 时分子的一半为实际有号积分时钟乘 $\chi_k$。这些是必要关系，未证明该时钟比有上界。

## 2　移频后保留严格余量

下述证明保留[原混合配方](../joint_flow/MIXED_ZH.md)和[全窗证明](../joint_flow/CENTERED_ZH.md)的参数 $s,C,p,b,\lambda,\eta,\theta,\ell,f,r,j,\alpha$。这里 $b=6a/s$ 为配方系数，不指漂移，$C=(1-s)/6$。令
$$
 w=\bar e_k v,\quad Z=X-U,\quad U=-D\sum_i d_i S_i e_i,\quad
 B_X=P(X^2-z),\qquad z=E\int X^2 .
$$
下标 i 处的 $e_i$ 为实保留基。$d_i$ 必须用全窗证明所选行的上端点。$w$ 的带宽可达 $1+\delta$。我们对所有旧对偶平方保留原始 $g,J,U_0,U_1$ 和同一真实 Z，绝不把 $P w$ 当作 w。下面 $O(\cdot)$ 常数只依赖有限张参数表和已经证明的统一静态矩。

**原能量。** 由原式配方，取
$Y_v=\bar e_k(v\nabla X-b\nabla Mv)$，$T=P(Xw)$。对任意 $\delta\le.1$，
$$
 Q(v)+\beta N^2\ge
 D E\|\partial v\|_{M,{\rm HS}}^2+\tfrac s6 E\|Y_v\|^2
 + C_\delta E\|T\|^2+p E\|\nabla v\|^2,\quad
 C_\delta=\{1-s(1+\delta)^2\}/6 .                              \tag{3}
$$
确实，乘积 $Xv$ 的频率在半径 2 内，$1-sK$ 在其上非负。组成 T 的移频前频率至多 $1+\delta$，故单独保留这一部分得到 (3)。其余原配方不变。

**源和主动项。** 直接有
$$
 H_0(w):=E\int X^2w/6-\beta F
       =H_k-9\delta^2 F-2ia E\int (k\cdot\nabla X) w .
$$
所以 $|H_0(w)-H_k|\le C'\delta N$。旧混合式 (3) 中以 w 取代归一化梯度，以 $w-F$ 取代其中心化部分，以 $H_0(w)$ 取代常量源，所有平移都乘以 F。该恒等式只使用两次分部和 $\int E w=F$。其中
$$
 w\nabla X-b\nabla Mw=Y_v+O_{L^2}(\delta N)
$$
由物理乘子 $\xi\mapsto i\xi(1-s|\xi|^2)$ 在半径 1.1 内的 Lipschitz 性得到。该差与 $\nabla Z$ 的一阶配对及源替换，在实部乘 $\bar F$ 后合计误差至多 $C'\delta N|F|$。$E\|\nabla Z\|^2$ 有统一上界，见原证明。任意固定小 $\varepsilon>0$ 下，误差至多 $\varepsilon |F|^2+C_\varepsilon\delta^2N^2$。

**乘积平移。** 第一处得分平移和常数平移合写为
$L_*=f X+rU$。在 (3) 对 $C_\delta\|T\|^2$ 用精确配方
$$
 C_\delta\|T\|^2=
 C_\delta\|T-(C/C_\delta)F L_*\|^2+
 2C\Re\langle F L_*,T\rangle
 - (C^2/C_\delta)|F|^2\|L_*\|^2 .                              \tag{4}
$$
这样源、零模和得分微分部分的系数与旧式逐项完全相同。将 $\eta\Re E\langle F KZ,T\rangle$ 按 (4) 的新中心移动，再用原 Young 配方。与旧表相比，常数改变仅来自 $C/C_\delta-1$ 及 $1/C_\delta-1/C$，所乘的是 $|F|^2$ 与 $L_*,KZ$ 的有界二阶矩及交叉矩。总改变为 $O(\delta)|F|^2$。这里没有把 $O(\delta)$ 乘到可能很大的 $H_k$ 上。

**场导数。** 全窗证明第 2 节的实对偶向量记为 $D_i=d_i[(a_i X+b_i)e_i+\lambda\nabla X\cdot\nabla e_i]$。现在对 $\partial_i v$ 的对偶向量为 $F e_k D_i$。同一上包 $M^{-1}\le I+K/3$ 在保留空间上成立。去掉输出投影，$\|\nabla(e_kD_i)\|^2=\|\nabla D_i\|^2+\delta^2\|D_i\|^2$，因 $D_i$ 为实。增加的对偶平方代价为 $O(\delta^2)|F|^2$，原本的 $D\sum_i E\|D_i\|^2$ 有统一上界。

**跨模平方与边缘频壳。** 取 $0<\varepsilon<1/2$，
$$
 E\|\nabla v\|^2\ge
 (1-\varepsilon)E\|\nabla w\|^2-\delta^2 N^2/\varepsilon .
$$
给中心化部分加减 $p(1-\varepsilon)\alpha E\|w-F\|^2$。使用与原式相同的 $K+\alpha$ 对偶逆，代价多至多 $O(\varepsilon)|F|^2$，因为
$\alpha>0$ 取有限个固定值，$\|B_X\|_2,\|U\|_2,\|Z\|_2$ 及相关乘子的二矩均有统一上界。少加的负项可以放宽为原来的 $-p\alpha(N^2-|F|^2)$。

必须把第二处得分平移改写为
$$
 B'=P_{\le1+\delta}(X^2-z)-2jU .
$$
$U,Z$ 仍在原球内，因而 $E\langle B',KZ\rangle$ 不变，$\|B'\|^2$ 的旧期望上界 $d-8jmJ+4j^2U_0$ 也不变。对 $K$ 的特征值 $k'\le1$ 按原混合式 (4) 保留精确交叉项。只在新增频壳 $1<k'\le(1+\delta)^2$ 上，Z 的该坐标为零，且
$$
 \frac{(k'-\theta)^2}{k'+\alpha}-(1-2\theta)
       =\frac{k'(k'-1)}{k'+\alpha}\le 2\delta+\delta^2 .
$$
因此新频壳所需额外代价至多为 $O(\delta)|F|^2$ 乘已知有界的 d，没有假定尖球边界层在实际稳态上能量消失。

总之，旧证书代入 $H_k,Q(v)$ 后仅需额外支付
$O(\varepsilon+\delta)|F|^2+C_\varepsilon\delta^2N^2$。以上全部分部、移频和配方适用于复 v，原代价始终乘 $|F|^2$ 再取实部，既未除以 F，也不需要 w 本身是某个标量场函数的梯度。全窗证明式 (9) 在有限行和所有端点有**严格**大于 .0105 的余量。先选固定 $\varepsilon$，再选 $\delta_0$ 并取充分大盒吸收第一项。其余静态消元和 Fisher 迹没有改变，得 (1)。

## 3　时间输入与有限时滞

若 $\dot v=\mathcal A v+\xi e_k$，则 $H_k=\xi-\dot F$，$Q(v)=m_k\Re(\bar F\xi)-\dot M_v/2$，$M_v=E\langle v,Mv\rangle$。由 (1)
$$
 \Re(\bar F A)\ge c|F|^2-\omega_k N^2+h_k\Re(\bar F\xi)
  +\frac d{dt}\left[\tfrac\ell4(M_v-m_k|F|^2)-\tfrac{h_k}2|F|^2\right].
$$
方括号非负，因为 $M_v\ge m_k|F|^2$。脉冲解初值为 $-h_k/2$，谐波解为常数。按[时间窗证明](DYNAMIC_ZH.md)即可得 (2)。固定盒的时间积分及移频后取极限只涉及同一真实过程。

对实单位波 $e$，记 $f_e=\int e X-E\int e X$，$s_e^2=E f_e^2$，$j_e=\langle e,b_{\rm drift}-D\partial\log\rho_{\rm state}\rangle$。有限时 $J_T=E[j_e\int_0^T P_t f_e\,dt\mid f_e]$，指数窗 $J_{\lambda}=E[j_e(\lambda-L)^{-1} f_e\mid f_e]$。以下令 $\chi_k\to\infty,\ \delta\to0$。取真实首次协方差半衰时间 $T_{1/2}$，及[预测证明](FORECAST_ZH.md)用 $f_e$ 定义的指数半值时间 $T_E=1/\lambda_*$。这两个时间都不需要外力。

| 质量窗 | 首次半衰电流下界 | 首次半衰时间比下界 | 指数半值电流下界 | 指数半值时间比下界 |
|---|---:|---:|---:|---:|
| $[0,.234]$ | .199 | 2.773 | .254 | 4.16 |
| $[0,.15625]$ | .288 | 5.573 | .327 | 8.36 |

各列均假设**相应**主动响应为 $o(\chi_k)$，即首次半衰用阶跃积分 $\int_0^{T_{1/2}} A_tdt$，指数半值用 $\int_0^\infty e^{-\lambda_* t}A_tdt$。电流列额外假设相应时间除以 $\chi_k$ 的上极限至多为 1，结论是 $\liminf E J/s_e^2$ 的下界。时间列额外假设相应 $\limsup E J/s_e^2\le0$，结论是该时间除以 $\chi_k$ 的下极限。两种附加假设不用同时满足。这些数也覆盖零模。

理由是 [CROSSING_ZH](CROSSING_ZH.md) 的 (1)、(2)、(6) 只需真实标量边缘分部和平方恒等式，单位输入的共同度量上界对实 Fourier 波仍成立。阶跃端点估计仍为 $O(\chi_k^{3/2})$。指数折扣时上式的非负方括号以 $2\lambda$ 倍进入，[预测证明](FORECAST_ZH.md) 式 (3)–(7) 中的 $e_\lambda$ 和预测器上包逐项适用。按顺序代入 $\mathfrak B=4.16,8.36$，四列即 $\tfrac12-\sqrt{3/(8\mathfrak B)},\ 2\mathfrak B/3,\ \tfrac12-1/(2\sqrt{\mathfrak B}),\ \mathfrak B$，保守向下舍入。

## 4　同波标量载荷

非零实波的直接主动载荷为 $G_e=\int e^2|\nabla X|^2$，有别于无权 $G$。每个上述实单位波及零模均满足
$$
 \liminf E[G_e k_T]/E k_T\ge .17295,\qquad \log(1+T)=o(V).
$$
这里 $k_T$ 用真实 $f_e$ 的边缘定义。证明采用[逐时热梯度证书](../fixed_bias/THERMAL_ZH.md)的最后一轮末窗鞅代表 $U_{\rm path}$，不是前两节静态得分的选权。按真实末窗分部，
$E_x\int e^2 \nabla X\cdot\nabla U_{\rm path}=g_{\rm path}$，因为逐位置 $\sum_i d_i|\nabla e_i|^2$ 为常数且 $\int e^2=1$。于是
$$
 E_x G_e\ge g_{\rm path}-\tfrac14 E_x\|e\nabla U_{\rm path}\|^2
 \ge \tfrac12(2g_{\rm path}-E_x\|\nabla U_{\rm path}\|^2).
$$
第一步用 $e\nabla U_{\rm path}/2$ 配方，第二步用 $\|e\|_\infty^2\le2$。原文最终有理下界大于 .34591，故保留 .17295 仍有严格余量。$\sqrt{G_e}$ 的末窗 Lipschitz 界只多 $\sqrt2$，端点坏概率仍指数小。有限时通量二矩估计使用 $E\|Db_{\rm drift} e\|^4\le C$，这直接来自实波及其空间导数上确界、全局四阶势能矩。方向得分四矩用单位末窗平移，漂移四矩用 R108。其余按 CROSSING_ZH 第 2 节即得。零模仍可用更强的 .3459。

复算先运行 joint_flow 的 check_mixed.py 与 check_centered.py，再运行本目录 [check_modulation.py](check_modulation.py)。最后一个脚本核对质量行、端点符号、附加频壳代数与数表，非零模的扰动论证仍需解析核对。没有新增物理积分或访问确认集，不将同波调制当作已完成的物理校准。
