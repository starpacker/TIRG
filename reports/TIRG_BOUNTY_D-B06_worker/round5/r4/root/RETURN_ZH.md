# 负质量下的零模反馈与真实时间谱

**结论。** 在下述有号割线下端成立的质量窗，真实零模磁化率与一项保留符号的反馈谱积分相互控制。只靠瞬时反馈方差变大不足以判定临界性。还给出只用非零模的充分排除条件，以及自平均临界候选的逐频检验。全篇只用真实非可逆动力学，不预设时间反演的方向信息。

## 1　变量以及唯一需要的静态下端

沿用上一轮 xi/FEEDBACK_ZH.md 的原零外场实 Galerkin 扩散。时间为 $s=R^2t_{\rm eng}=9t_{\rm phys}$。单独取正驱动 $a=.18\sqrt3$，令 $q=\int\psi,\ \eta=\psi-q$，
$$
 A=\int\eta^2,\quad G=\int |D\eta|^2,\quad C=\int\eta^3,\quad
 H=aG-C/18,\quad m=Eq,\quad W=q-m,\quad S=EW^2,\quad \chi=VS .
$$
$\delta$ 在本篇表示减去真实稳态期望。设
$$
 \begin{aligned}
 F&=\delta(H-q\,\delta A/6),\qquad H_m=H-m A/6,\\
 K(q)&=\tau+ EA/6+(q^2+qm+m^2)/18,\\
 b_0&= -\delta(KW)+F,\qquad
 dW=b_0\,ds+\sqrt{2/V}\,dB_s .
 \end{aligned} \tag{1}
$$
$F$ 有一个瞬时的 $q$ 因子。$H_m,A$ 只取非零模，$m$ 是确定的总体均值。上轮定义的 $\Lambda=\tau+E\int\psi^2/6$、$\mathcal B_0$ 满足
$$
 \Lambda-\mathcal B_0=\chi^{-1},\qquad
 \mathcal B_0=\Lambda-\frac{E KW^2}S+\frac{E WF}S .
$$
本篇第一项结果只需要
$$
 E KW^2\ge d_0 S,\qquad d_0>0\ \text{与盒无关}. \tag{2}
$$
这是有号割线的平均下端，等价于 $\chi^{-1}+E WF/S\ge d_0$，不预设 $K$ 逐点正。可代入同轮静态证书在各自适用窗内的常数。更浅的负质量区也可只用上轮结果。例如 $-.1\le\tau\le0$ 时上一轮的 $EA>.750$ 已给 $K>.025$。

以下常数只依赖质量窗和 $d_0$。可统一使用
$$
 \|KW\|_{L^2(\mu)}+\|W A\|_{L^2(\mu)}+
 \|W q\|_{L^2(\mu)}+\|W b_0\|_{L^2(\mu)}\le C\sqrt S .\tag{3}
$$
说明这一相对估计。令 $Q=\int\psi^4$。其主耗散为 $-2\|\Pi\psi^3\|^2/9$，其余漂移按 Young 只花一半和 $C(1+Q)$，因带限 Bernstein 给 $\|D\psi\|_4\le C\|\psi\|_4$。Itô 修正是 $12(N/V)\int\psi^2$，括号率 $32\|\Pi\psi^3\|^2/V$。利用 $\|\Pi\psi^3\|\ge Q^{3/4}$，对足够小的固定 $c>0$ 用 $e^{cVQ}$ 的有界凹截断，负区控制 $E e^{cVQ}\le C e^{C V}$。具体可取光滑递增凹截断，在 $[0,M]$ 斜率 1，在 $[2M,\infty)$ 为常数，最后送 $M$ 到无穷。因此在固定大 $Q$ 之外，多项式矩的费用指数小。各因子在 $Q$ 有界区都受常数控制，且上一轮方向得分地板给 $S\ge c'/V$。这证明 (3)。不需假定 $W/\sqrt S$ 峰度有界。

## 2　动态双侧判据

对任意中心稳态量 $X$，定义真实过去的指数平均
$$
 U_X(s)=\int_0^\infty e^{-t}X(s-t)\,dt,\qquad
 \mathcal P(X)=E U_X^2
 =\int_\mathbb R\frac{d\nu_X(\omega)}{1+\omega^2}
 =\int_0^\infty e^{-t} E[X(0)X(t)]dt . \tag{4}
$$
$\nu_X$ 是全实轴协方差谱，质量为 $E X^2$。最后一个等式可直接在两重积分按时间排序得到。滤波器只作证明工具，单位频率取自 $s$ 单位，未改变电影相机。双侧判据为
$$
 \boxed{\qquad c\,\chi\le 1+V\mathcal P(F)\le C\,\chi .\qquad} \tag{5}
$$
先对 (1) 在过去积分。设 $N_B=\sqrt{2/V}\int_{-\infty}^s e^{-(s-l)}dB_l$，则
$$
 U_F=W-U_W+U_{\delta(KW)}-N_B,\qquad E N_B^2=1/V .
$$
由 (3)、Jensen 和 $S\gtrsim1/V$ 得右端。反向用 $Y=W-U_F$，其真实演化是
$$
 dY=(-\delta(KW)+U_F)ds+\sqrt{2/V}\,dB .
$$
稳态二矩给出精确的有号等式
$$
 E KW^2=\frac1V+E[(1+K)W\,U_F]-E U_F^2 .\tag{6}
$$
由 (2)–(3)，$d_0 S\le 1/V+C\sqrt{S\mathcal P(F)}$，得到左端。这里没有付 $\|F\|_2$ 的费用，平方负项也可保留。若 $\chi$ 发散，真实的滞后配对 $E[(1+K)W\,U_F]$ 必须为正且至少 $d_0 S-o(S)$。大的 $E F^2$ 本身无此保证。

## 3　只用非零模的两个真实时间谱

令 $U=U_{\delta H_m},\ T=U_{\delta A}$。则
$$
 F=\delta H_m-\delta(W\delta A)/6,\qquad
 d(W-U)=[-\delta(KW)-\delta(W\delta A)/6+U]ds+\sqrt{2/V}\,dB_s .
$$
对 $W-U$ 作稳态平方测试，再对 $W^2 T$ 作稳态乘积测试，分别得
$$
 \begin{aligned}
 E KW^2
 &=V^{-1}+E[(1+K)W U]-E U^2
    +\tfrac16 E[U W\delta A]-\tfrac16 E[W^2\delta A],\\
 E[W^2\delta A]&=E[(W^2-2Wb_0)T].
 \end{aligned}\tag{7}
$$
第二式中 $E T=0$ 消去 Itô 常数。两个平均都用实际过去。于是
$$
 \boxed{\quad
 1+V\mathcal P(\delta H_m)\ \lesssim\ \chi\
 \lesssim\ 1+V\mathcal P(\delta H_m)+V\mathcal P(\delta A).
 \quad}\tag{8}
$$
右端由 (7) 和 (3) 给出。左端用 $U=U_F+U_{\delta(W\delta A)}/6$ 和 (3)、(5)。特别地，若这两个非零模时间谱的加权积分均为 $O(V^{-1})$，则排除磁化率发散。若 $V\mathcal P(\delta H_m)$ 发散，则磁化率一定发散。若 $\chi$ 发散而 $\mathcal P(\delta H_m)=o(S)$，则只有一条剩余通道，
$$
 E[(2Wb_0-W^2)T]\ge 6d_0 S-o(S),\quad
 E[W^2(A-EA)]\le-6d_0 S+o(S).
 \tag{9}
$$
这强制非零模功率在按零模偏差平方加权的稳态里有宏观亏损。若能证 $E[W^2(A-EA)]\ge-(6d_0-\epsilon)S$，就只需一个 $\delta H_m$ 时间谱，(8) 两端同阶。

上式没有假设隐藏场与零模独立。与 (5) 的区别在于 (8) 内的两个谱都只含非零模。它们的法则仍来自原有零模反馈的实际稳态。

**生成元版本。** 令 $\mathcal S$ 为真实生成元 $L$ 的非负对称部分，闭形式为 $E|\nabla f|^2/V$。$u=(1-L)^{-1}X$ 满足
$$
 \mathcal P(X)=\langle X,u\rangle=\|(1+\mathcal S)^{1/2}u\|^2
 \le\langle X,(1+\mathcal S)^{-1}X\rangle .
$$
这是单侧不等式。对称部分能量小不保证真实时间谱集中在低频。三个源 $F,H_m,A$ 的 $E\|\nabla X\|^2$ 均一致有界，由 $Q$ 的矩及带限投影直接验证。所以若某一源有 $\mathcal P(X)\gtrsim S$，其对称谱在 $\lambda\le M/\chi$ 至少有 $cS$ 的中心质量，取足够大固定 $M$ 即可。理由是以上截止的高谱质量至多 $C\chi/(MV)$。这是零荷的必要条件。

## 4　浅负质量区的单源判据与噪声地板

同轮 conditional/CONDITIONAL_ZH.md 给出 $-.115\le\tau\le0$ 下的纯隐藏单项下端 $E KW^2+E[W^2\delta A]/6\ge d_1 S$，可取 $d_1=.002$。此时 (7) 立刻给出
$$
 \boxed{\quad c\chi\le 1+V\mathcal P(\delta H_m)\le C\chi.\quad} \tag{10}
$$
这里已经不需要 $q$ 的涨落形状、能量自平均或零模的滤波读数。只需非零模的二次、三次和一个总体均值。$-.10\le\tau\le0$ 可用 $d_1=.017$。这个结论沿用该证明所需的逐时尾界。第 2 节的 (5) 不依赖这项尾界。

若用全场 $F$，还可将 (6) 完全化成零频 resolvent 上的正量。对任意固定 $\kappa>0$ 取滤波核 $e^{-\kappa t}$。上文的 $-EU_F^2$ 变为 $-\kappa EU_F^2$，交叉系数 $1+K$ 变为 $\kappa+K$，从而只控制任意一种固定阻尼就足以作 (5) 的检验。不可在这个论证中无代价地令 $\kappa$ 随盒趋零。

## 5　真正慢化要求反馈也跟着变慢

设 $S\to0,\ \chi\to\infty$，且满足两个可独立核对的条件
$$
 \frac{E[W^2(W^2+(\delta A)^2)]}{S}\longrightarrow0,\qquad
 0<\lambda_*\le\Lambda\le\lambda^* .\tag{11}
$$
前一项例如由标准化峰度有界及 $\operatorname{Var} A\to0$ 保证，因 (3) 所用尾界使 $\delta A$ 四矩也趋零。后一项在上轮已证窗口内成立。**这一节无需先证明割线下端 (2)。**

精确地写
$$
 dW=(-\Lambda W+\delta H_m+R_0)\,ds+\sqrt{2/V}\,dB ,
 \quad
 R_0= SW/6-\delta\big(m W^2/6+W^3/18+W\delta A/6\big).
$$
由 (11) 和固定大 $Q$ 之外的尾界，$\|R_0\|_2=o(\sqrt S)$。令
$$
 T_\Lambda(s)=\int_0^\infty e^{-\Lambda t}\delta H_m(s-t)\,dt,\qquad
 e_R=\frac{\|R_0\|_2}{\Lambda\sqrt S}+\frac1{\sqrt{\Lambda\chi}} .
$$
由于噪声卷积的二矩为 $1/(\Lambda V)$，有
$$
 \frac{\|W-T_\Lambda\|_2}{\sqrt S}\le e_R,\qquad
 \boxed{\quad
 \sup_{I}\left|
 \frac{\nu_W(I)}S-
 \frac1S\int_I\frac{d\nu_{H_m}(\omega)}{\Lambda^2+\omega^2}
 \right|\le e_R(2+e_R)\to0.\quad} \tag{12}
$$
这里 $\nu_{H_m}$ 总取中心谱，$I$ 可取随 $R$ 收缩的任意 Borel 频带。在共同的双侧平稳路径空间，时间平移为幺正群。对 $W,T_\Lambda$ 同时施加其频带正交投影，差范不会变大，再用平方差即得上式。这里既没有假定输出和噪声独立，也不需谱密度存在。取全带得到精确渐近系数，取 $|\omega|\le\Omega_R\to0$ 得
$$
 \frac{\nu_{H_m}([-\Omega_R,\Omega_R])}S
 =\Lambda^2\,\frac{\nu_W([-\Omega_R,\Omega_R])}S+o(1).
 \tag{13}
$$
因投影后的复振幅也相差 $o(\sqrt S)$，在这个带内 $\delta H_m-\Lambda W$ 的平方范为 $o(S)$，即两者必须同相。由此排除只在快频段有质量的非零模反馈支撑慢零模的可能。

若独立的归一化零模自相关在 $[0,T_R]$ 保持 $\ge e^{-1}$ 且 $T_R\to\infty$，则其时间均值的方差至少为 $S/e$。频率响应平方为 $\mathrm{sinc}^2(\omega T_R/2)$，在 $|\omega|>M/T_R$ 至多 $4/M^2$。故对任意 $M>2\sqrt e$ 有
$$
 \nu_{H_m}([-M/T_R,M/T_R])
 \ge\Lambda^2 S(e^{-1}-4/M^2-o(1)).
$$
特别取 $M=8$ 得比例至少约 $.3053$ 乘 $\Lambda^2 S$。若零模时钟只在离散时刻有界，需另控插值，不能直接套用。该时钟亦不能替代原首壳的独立时钟。

**一个判别细节。** $H_m$ 是三种隐藏量的有符号组合。必须对 $aG-C/18-mA/6$ 先组合再作谱积分。若把三个自谱相加，上述同相结论及 (5)–(13) 中的下端都不能由此得到。
