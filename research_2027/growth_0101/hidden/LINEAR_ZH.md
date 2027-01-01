# 两个深点的隐藏零模由固定物理时间位移线性控制

**定理。** 原三维 M1，零外场，固定 $a=.18\sqrt3$，单位球投影。
每个 $\beta=-\tau\in\{.15625,.234\}$，充分大且固定的 $T$，
充分大盒的真实稳态均满足
$$
 \boxed{\qquad H+\Delta_{\{0\}}\le C U_T,\qquad
 U_T=\frac VT\int_0^T E_\mu (q_t-q_0)^2dt .\qquad}                 \tag{1}
$$
$H=V E_\mu\operatorname{Var}(q\mid Y)$，$q=\int X$，$Y=X-q$。
常数不依赖体积，也不要求归一化四矩有界。
于是两个深点的任意零频集中序列 $U_T/\chi\to0$，
都有 $P_{\{0\}}^{\rm snap}/\chi\to1$ 和 $\Delta_{\{0\}}/\chi\to0$。
源于方向增量的那一部分不能单独承载这种慢峰。
这仍允许由单帧可预测部分承载的真实临界峰。

第一点见[时间位移定理](../analysis/SPEED_ZH.md)。
以下证明第二点 $\beta=.234$，直接处理[同帧二阶割线](SHARED_ZH.md)
可能发生在稀有样本或很小的零模差上的问题。
关键是对比有限时间内两份确定初值的真实响应。
不对两点初值的高场强行施加同一条后续轨迹。

## 1. 任意初态的共同准备

设 $\Pi=P-L$ 保留非零模，$K=-\Delta$，$D=V^{-1}$，空间积分为 Haar 概率平均。
从任意确定初态按真方程跑固定充分长的 $S$，末态记为 $X=q+Y$。
本节至第 5 节的 $E$ 都包括该次准备和必要的独立新热浴。
记 $Z=\|X\|^2,A=\|Y\|^2,G=\|\nabla Y\|^2,C_3=\int Y^3$，
$Q_Y=\int Y^4$，$C_K=\langle K Y,Y^2\rangle$。
另记 $Q(X)=\int X^4$，$J(X)=Db(X)$。
$P_t$ 表示真转移半群。

按 [SHARED_ZH.md 第 1 节](SHARED_ZH.md)，若 $E Z\le1.45$，有同一个
终端得分场 $U=D\sum_i d_i\xi_i e_i$，非零模的完全壳权 $d_i$ 有界。
置 $J_d=D\sum_i d_i,g_d=D\sum_i k_i d_i$，$k_i$ 为 $K$ 本征值。
对终态可微向量函数 $v(X)$，
$$
 E\langle U,v\rangle=D E\operatorname{tr}(T_d\partial_X v),
 \qquad T_d e_i=d_i e_i,\quad T_d1=0 .
$$
有 $E\langle Y,U\rangle=J_d$，$E\langle KY,U\rangle=g_d<.5$，
$E\langle Y^2,U\rangle=E\langle Y^2,KU\rangle=0$，以及
$$
 E\|Y-U\|^2\le E A-.84,\quad
 E\|\nabla(Y-U)\|^2\le E G-.395,\quad
 |E C_K|^2\le E(Q_Y-A^2)(E G-.395).                                  \tag{2}
$$
定量余量见 [check_linear.py](check_linear.py)。
本篇只对确定初态的准备律用得分，不需要得分在小概率集合上集中。
在以下估计中 $S$ 一次固定，取到满足这些有严格余量的准备条件。

还要在 $X$ 上加任一有界确定常量 $p$，保持 $Y$ 相同，随后沿真方程运行
$0\le s\le1$，记作 $X_s$，$X_0=X+p$。
有
$$
 \sup_{p,s} E[\|b(X_s)\|^2+Q(X_s)]\le C,\qquad
 E\|X_s-X_0\|^2\le Cs,\quad E\|X_s-X_0\|_4^4\le C\sqrt s.         \tag{3}
$$
证明取 $c=.066$，$G_c=I-cK$，$M=G_c^{-1}$。
[共同度量证明](METRIC_ZH.md)第 1 节的配方在该 $c$ 也成立，
因为 $1-4c>0,9c/6>a^2$。于是
$$
 \mathcal L\langle b,M b\rangle\le C(1+\|b\|^2)
$$
由 [TIME_ZH.md 第 1 节](TIME_ZH.md) 及 $Q^{3/2}\le C(1+\|b\|^2)$ 得到。
在准备结束前一单位时间内，$E\|b\|^2$ 的积分有界，
用 $\mathcal L(9\|\nabla X\|^2/2+Q/72)\le C-c_1\|b\|^2$ 即得。
对上述微分不等式用 Grönwall 可将二矩界传至准备终点。
常量平移使漂移变化二范数至多 $C(1+Q^{1/2})$，再用同一不等式传至 $s$。
空间二范数增量由真方程得到。四范数增量用
$$
 \|X_s-X_0\|_4^4\le 4\langle P(X_s^3-X_0^3),X_s-X_0\rangle
$$
及 $\|P X_s^3\|\le C(1+\|b(X_s)\|+\sqrt{Q(X_s)})$。
所有固定阶 $Q(X_s)$ 矩也一致有界，由有限时长真流关于热浴的
四范数浓缩和初始四范数矩得到。具体地准备段用确定初态、统一平均四矩，
其后对 $X_0$ 条件化，用势能漂移给
$E[Q(X_s)\mid X_0]\le C(1+Q(X_0))$，再用相同浓缩。
因此准备终点的 $q,A,G,C_3,Q_Y,C_K$ 等固定四范数球上
一致 Lipschitz 的量，与各自期望在任意固定 $L^p$ 中之差随盒增大趋零。
后面取子列时，这些有界矩的标量极限仍用相同符号表示。

## 2. 短时变分的两种投影

以下所有小时间余项在确定的准备初态、大盒和上述有界平移上统一。
$J_{r,s}$ 为原流从 $r$ 到 $s$ 的导数，$J_s=Db(X_s)$。
分解 $J_{0,s}1=r_s+j_s$，$r_s$ 为零模，$j_s=\Pi J_{0,s}1$。
写 $Y_s=\Pi X_s$，
$$
 c_s=\beta-\|X_s\|^2/6,\qquad W_s=-\Pi X_s^2/6 .
$$
由直接变分，
$$
 \dot r_s=c_s r_s+\langle W_s+2a K Y_s,j_s\rangle ,
 \qquad \dot j_s=\Pi J_s j_s+W_s r_s .                              \tag{4}
$$
共同度量给 $\|J_{r,s}\|\le e^{\beta(s-r)}/\sqrt{1-c}$，
由 $J_{0,s}1-1=\int_0^s J_{u,s}J_u1\,du$ 及 $J_u1=\beta-P X_u^2/6$ 得
$\|J_{0,s}1-1\|_{L^p(\mathrm{prob};L^2)}\le C_p s$
对固定 $p\ge2$ 成立。由 (3)，$W_s-W_0$ 在二矩中一致趋零。
因为 $G_c$ 与 $\Pi$ 交换，限制到非零模的传播也有同一界。因此
$$
 (E\|j_s\|^2)^{1/2}\le \frac{s}{\sqrt{1-c}}(E\|W_0\|^2)^{1/2}+o(s). \tag{5}
$$

先用场自身作探针。对 $\langle Y_s,j_s\rangle$ 用 Itô 公式，
$E\|J_s^\top Y_s\|^2\le C$，因为其中 $P(X_s^2Y_s)$
可由 $P X_s^3$ 和零模乘 $P X_s^2$ 控制，主动项配对
$Y_s\nabla X_s$ 只需四矩与带限导数界。
故含 $j_s$ 的漂移积分是 $O(s^2)$。
再由 (3) 把终时 $Y_s$ 换成初时 $Y$，得到
$$
 E\langle Y,j_s\rangle=s E\langle Y,W_0\rangle+o(s).                 \tag{6}
$$

再用热探针。记 $u=q+p$，则
$$
 E\langle U,j_s\rangle=-s J_d E u/3+o(s),\qquad
 E\langle K U,j_s\rangle=-s g_d E u/3+o(s).                          \tag{7}
$$
证明对准备末态 $X$ 使用第 1 节的终端分部，真未来热浴独立。
以 $T=T_d$ 或 $K T_d$，所得迹为
$$
 D E\int_0^s\sum_i\langle v_i,
      D^2 b(X_l)[w_i,J_{0,l}1]\rangle dl,
 \quad v_i=J_{l,s}^\top T e_i,\quad w_i=J_{0,l}e_i .
$$
这里 $T\Pi=T$。有限盒下由二阶流变分公式和截断可作上述微分。
先将最后一个方向换成 1。此时 $D^2 b(X_l)[w,1]=-P(X_l w)/3$，
该算子的 Hilbert–Schmidt 范数平方至多 $CV\|X_l\|^2$。
从 $J_{r,t}-I=\int_r^t J_v J_{r,v}dv$ 与
$E\|J_v\|_{\rm HS}^2\le CV$，
得到 $(D E\|J_{r,t}-I\|_{\rm HS}^2)^{1/2}\le C(t-r)$。
故两侧传播都可换为恒等，总代价 $O(s^2)$。
按完整壳求和，再用 (3) 即得 (7) 的主项。

剩余方向 $e_l=J_{0,l}1-1$。逐点有
$D\sum_i(|w_i|^2+|\nabla w_i|^2+|v_i|^2)\le C$，
因传播算子范数有界，评价及一阶导数评价的范数至多 $C\sqrt V$。
又反向传播的共同度量耗散给
$D\sum_i\int_0^s\|X_l v_i\|^2dl\le C$，逐路径成立。
故三次项的迹余量由 Cauchy 控制为
$$
 C E\left(D\sum_i\int_0^s\|X_l v_i\|^2dl\right)^{1/2}
      \left(\int_0^s\|e_l\|^2dl\right)^{1/2}\le C s^{3/2}.
$$
主动二次项用 $\|\nabla e_l\|\le\|e_l\|$ 及上述逐点评价界得 $O(s^2)$。
这证完 (7)。此处没有把算子范数意义的短时传播误差假定成全盒一致小量。

## 3. 保留真实的高场反馈，不换成瞬时导数

由 (4)，$r_s=1+s c_0+o(s)$ 在二矩中成立，用 (3) 及各固定阶矩界即可。
对 $\|X_s\|^2$ 用 Itô 公式，记 $n_V=D\operatorname{tr}P$，
$$
 E c_s=E c_0-\frac{s}{3} E[\langle X_0,b(X_0)\rangle+n_V]+o(s).
$$
确因 $\langle X,b(X)\rangle$ 可写成四范数球上一致连续的多项式，
由 (3) 得到一致余项。积分得
$$
 E(r_t-1)=t E c_0+
 \frac{t^2}2 E\left[c_0^2-\frac{\langle X_0,b(X_0)\rangle+n_V}{3}\right]
 + E\int_0^t \langle W_s+2a K Y_s,j_s\rangle ds+o(t^2).              \tag{8}
$$

对最后积分中的 $W_s$，保留 $M$ 度量。由 (4)
$$
 \frac12\frac d{ds}\langle j_s,M j_s\rangle
 \le \beta\|j_s\|_M^2+r_s\langle W_s,M j_s\rangle .
$$
先将右边 $r_s$ 换成 1，期望积分代价为 $O(t^3)$。
再用 $\|M-I\|\le c/(1-c)$ 及 (5)，得到
$$
 \frac2{t^2} E\int_0^t \langle W_s,j_s\rangle ds
 \ge E\|j_t/t\|^2-.075 E\|W_0\|^2+o(1),                             \tag{9}
$$
因为 $c/(1-c)^{3/2}<.075$。以下只在 $E Z\le1.45$ 用 (9) 的热探针下界。

考虑大盒子列、时间 $t\downarrow0$、平移参数趋于某一有限值。
记 $u$ 为平移后初态零模的标量极限。仍用 $A,G,C_3,Q_Y,C_K$ 表示
准备末态的集中极限，取 $g_d$ 收敛子列。置 $R_Y=Q_Y-A^2$，
$S_u=R_Y+4u C_3+4u^2 A$。由球投影二范数收缩，
$\limsup E\|W_0\|^2\le S_u/36$。由 (2)、(6)、(7)，
$$
 E\langle Y-U,j_t/t+uY/3\rangle\longrightarrow-C_3/6 .
$$
这里符号 $u$ 在左边为极限常数。
若 $C_3\ne0$ 则由 (5) 必有 $A>.84$。
用 Cauchy 再按 (6) 展开平方得
$$
 \liminf E\|j_t/t\|^2\ge
 \frac{C_3^2}{36(A-.84)}+\frac{u C_3}9+\frac{u^2 A}9 .                \tag{10}
$$
对主动项，先用 (3) 把 $Y_s$ 换成 $Y$，再以 $Y=U+(Y-U)$ 分开。
由 (7)、(2)、(5)，
$$
 \liminf \frac2{t^2} E\int_0^t\langle KY_s,j_s\rangle ds
 \ge -u g_d/3-\frac{\sqrt{G-.395}\sqrt{S_u}}{6\sqrt{1-c}}.           \tag{11}
$$
这一步保留了热探针与真实响应之间的符号。

## 4. 在退化割线上得到统一的正二阶响应

令 $0<\delta\le D_*$，$D_*$ 为任意固定大常数。定义确定初态准备下的均值
$$
 R_t(\delta)=E\left[\frac{P_t q(X+\delta)-P_t q(X)}\delta-1\right],
 \qquad \lambda=A/6-\beta+
        \frac{q^2+q(q+\delta)+(q+\delta)^2}{18}.
$$
平移 $p=\theta\delta$，$0\le\theta\le1$。沿线段平均 (8)，
$R_t(\delta)=\int_0^1 E(r_t-1)d\theta$，一次项恰为 $-t E\lambda$。
记
$$
                 B_t=\frac{2}{t^2}(R_t(\delta)+t E\lambda).
$$
所有准备初态下 $|B_t|\le C$，直接用 (3)、(4)、(5)、(8)。
存在固定 $t_0,\eta>0$，使在充分大盒上，
$$
 E q\ge.01,\qquad |E\lambda|\le\eta,\qquad
 |E b_q(X)|\le\eta
 \quad\Longrightarrow\quad B_t\ge .02\quad (0<t\le t_0).          \tag{12}
$$
下面按任意违例序列 $V\to\infty$，$\eta,t\to0$ 证明。
由 $E Z\le6(\beta+E\lambda)$ 可用 (2)。
取 $q,\delta$ 的极限为 $q_2\ge.01, q_1-q_2\ge0$。
极限等式为
$$
 A=6\beta-(q_1^2+q_1q_2+q_2^2)/3\le1.404,\qquad
 C_3=18aG+q_1q_2(q_1+q_2)\ge18aG .
$$
对任一 $\theta$，$u=q_2+\theta(q_1-q_2)$。
写 $f(u)=\beta u-(u^3+3uA+C_3)/18+aG$，则
$u f(u)\le\beta u^2$，因为 $C_3\ge18aG$。
直接展开，
$$
 \lim E\langle X_0,b(X_0)\rangle
 = u f(u)-9G+\beta A-(Q_Y+3uC_3+3u^2 A)/18+a C_K/2 .
$$
将 (9)–(11) 放入 (8)，丢弃非负 $3E c_0^2$，
得到此 $\theta$ 对 $3B_t$ 的极限下界
$$
 \begin{split}
 9G-n-\beta A + Q_Y/18+\frac{C_3^2}{12(A-.84)}
 +u C_3/2+u^2 A/2-u f(u)-2a u g_d\\
 -a C_K/2-\frac{a}{\sqrt{1-c}}\sqrt{G-.395}\sqrt{S_u}-.075 S_u/12 .
 \end{split}                                                       \tag{13}
$$
$|C_K|\le\sqrt{(G-.395)R_Y}$ 且 $R_Y\le S_u$。
两项带平方根的代价合计至多
$.48\sqrt{G-.395}\sqrt{S_u}\le9(G-.395)+.48^2 S_u/36$。
设 $e=.075/12+.48^2/36$。则与 $u$ 有关的剩余项至少
$$
       u[(1/2-4e) C_3-2a g_d]+u^2[(1/2-4e)A-\beta]\ge0.
$$
又由 $E\langle U,Y^2\rangle=0$ 和 (2)，
$R_Y\ge C_3^2/(A-.84)$。所以 (13) 至少
$$
       9\cdot .395-n-\beta\cdot1.42+
       .126\,(5.6\cdot .395)^2/(1.42-.84)>.08 .
$$
[脚本](check_linear.py)逐项核验这些有理余量。
(8) 的二阶系数一致有界，故可用 Fatou 对 $\theta$ 积分，
得 $\liminf 3B_t\ge.08$，矛盾。证明了 (12)，包括 $\delta\to0$。

## 5. 固定少量时刻及任意小差值

由 (12) 可选固定有限时刻集 $\mathcal T\subset(0,1]$ 及 $c_2>0$，
使在 $E q\ge.01$ 时对每个 $0<\delta\le D_*$，
下列三个量中至少一个大于 $c_2\delta$，其中 $t$ 可在 $\mathcal T$ 中选取，
$$
 |E[P_t q(X)-q]|,\qquad
 |E[P_t q(X+\delta)-q-\delta]|,\qquad
 \delta |R_t(\delta)| .                                              \tag{14}
$$
若 $|E b_q(X)|>\eta$，由 $E[P_t q(X)-q]=t E b_q(X)+o(t)$
选固定小 $t$ 即可，统一性由 (3)。
若 $|E\lambda|>\eta$，用 $R_t=-tE\lambda+O(t^2)$ 即可。
其余情况取固定小 $t\le t_0$，再固定 $0<\epsilon<1$ 使
$\epsilon\sup|B_s|<.01$，则
$$
 R_t-\epsilon^{-1}R_{\epsilon t}
    =t^2(B_t-\epsilon B_{\epsilon t})/2\ge .005 t^2 .
$$
这给出 (14)。由三角不等式，前两个量的最大值亦至少为
$c_2\delta/2$。

对 $z$ 定义 $D_t(z)=P_t q(z)-q(z)$，
$F_*(z)=\max_{t\in\mathcal T}|D_t(z)|$。
这些函数在场二范数上有统一 Lipschitz 常数 $C_*$，由共同度量得到。
对固定 $\delta$，(14) 和准备段的真热浴浓缩给
$$
 \Pr\{q\ge.02,\ F_*(X)+F_*(X+\delta)<c_2\delta/4\}
       \le C e^{-c_3 V\delta^2}.                                    \tag{15}
$$
若该准备初态有 $E q<.01$，直接对 $q$ 浓缩得到同一结论。
常数与准备初态无关，混合后适用于稳态。

为了让 $\delta$ 可以依赖于样本，取几何网格
$\delta_j=D_*(1+\rho)^{-j}$，$j=0,1,\ldots$，
固定充分小 $\rho>0$ 使 $C_*\rho<c_2/8$。
若 $\delta\in(\delta_{j+1},\delta_j]$ 且 $q\ge.02$，
则除去 (15) 在 $\delta_j$ 的坏事件 $E_j$ 外，
$F_*(X)+F_*(X+\delta)\ge c_2\delta/8$。
于是对任意这样的同帧差，逐样本有
$$
 \delta^2\le C\big(F_*(X)^2+F_*(X+\delta)^2\big)
          +\sum_{j\ge0}\delta_j^2\mathbf1_{E_j}(X).
$$
坏项在稳态的期望至多 $C\sum_j\delta_j^2 e^{-c_3V\delta_j^2}\le C/V$，
以 $V\delta_j^2=1$ 分界即见。没有加入对数损失。

在同一 $Y$ 上条件独立抽取两份 $q$，按大小排序并取小者为 $X$ 的零模，
差值为 $\delta$。每个排序后边缘的密度相对原稳态至多 2。
选 $D_*$ 足够大，超出部分的二矩由势能尾控制为指数小。
低于 $.02$ 的部分按 [SHARED_ZH.md 第 3 节](SHARED_ZH.md)
用固定时间正偏置及 $U_T/V$ 控制，先把两份都限制在固定四矩球内。
最后 $E_\mu F_*^2\le C U_T/V$，由
[时间位移式 (3)](../analysis/SPEED_ZH.md)及 $T\ge2$。
所以 $2H/V=E\delta^2\le C(U_T+1)/V$。
由 $U_T\ge c_T$ 及原方向增量上界即得 (1)。
