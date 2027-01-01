# 第二深点的两个指定短时刻与逐态隐藏方差控制

固定原 M1 的 $\beta=.234$，$a=.18\sqrt3$，$V=R^3$，$D=1/V$，原单位尖球 $P$、零外场和真实平稳时钟。只删零模，$q=\int X$，$Y=X-q$，$H_0$ 表示非零模投影，$K$ 是物理负 Laplacian。沿用[有限时间位移](../analysis/SPEED_ZH.md)的
$$
 U_T=\frac VT\int_0^T E_\mu(q_t-q_0)^2dt,\qquad
 H=V E_\mu\operatorname{Var}(q\mid Y).
$$

**定理。** 对充分长而固定的 $T$，在充分大盒有
$$
                 \boxed{\qquad H+\Delta_{\{0\}}\le C_T U_T .\qquad}    \tag{1}
$$
第一点已有同一结论。与[有限时刻的另一证明](../hidden/LINEAR_ZH.md)独立，本篇给出一个更局部的结论。只需指定两个时刻 $t,t^2$，对于同一份良态剩余场上的两个候选零模，在全部充分小的 $t$ 上同时得到逐态割线界 (8)，没有随候选间隔变坏的例外概率。证明不在整个非线性热环上作二阶时间展开，只在两个受控的非零模方向测试，再用未改度量的割线能量保留其余方向的符号。

## 1. 单帧的准备

设 $A=\|Y\|^2$，$G=\|\nabla Y\|^2$，$L_2=\|KY\|^2$，$Q_Y=\int Y^4$，$C_3=\int Y^3$，$C_K=\langle KY,Y^2\rangle$，$Z=q^2+A$。当 $Z\le1.42$ 时，对每个固定 $\epsilon>0$，除去概率 $C_\epsilon e^{-c_\epsilon\sqrt V}$ 的事件，有
$$
 \begin{gathered}
 A\ge .85,\qquad G\ge .399,\qquad G-L_2\ge .14,\\
 C_3^2\le(A-.85)(Q_Y-A^2)+\epsilon,\qquad
 C_K^2\le(G-.399)(Q_Y-A^2)+\epsilon .                                \tag{2}
 \end{gathered}
$$
用[同帧得分证明第 1 节](../hidden/SHARED_ZH.md)的同一组移位。其 (3) 的三个壳权现在为 $1,k,k(1-k)$，其中 $k$ 是物理波数平方。以该文的 $I,d$，三条 $\int_*\text{权}\,(2d-d^2 I)$ 下界分别为 $.85060,.39945,.14544$，见[有理核验](check_second.py)。第三条直接用逐壳平方配方，乘非负权 $k(1-k)$ 再相加。前两条有严格余量，故该文的终场浓缩支持 (2) 中略大的常数。第一项非线性界放宽了 $\|H_0Y^2\|^2\le Q_Y-A^2$，第二项使用 $\|K(Y-U)\|\le\|\nabla(Y-U)\|$，其中 $U$ 是该文得分场。

以下还可去掉 $\|b(X)\|>M$ 的事件，其概率至多 $C\exp(-c V^{4\delta})$，$M$ 是固定充分大常数，$\delta>0$ 来自[空间递推式 (1)](SPATIAL_ZH.md)。为证此点，记该文 $W=1+\|b\|_{(I-.12K)^{-1}}^2$，$U_0=1+9\|\nabla X\|^2/2+\int X^4/72$。有 $\mathcal L U_0\le C-cW$，$U_0\le C W^{2/3}$ 和 $\mathcal L W\le C W$。从任意完整初态出发，标量比较给 $E U_0(X_1)\le C$，再积分得 $\int_1^2 E W(X_s)ds\le C$，最后一条漂移界给 $E W(X_2)\le C$。逐态 $\|PX^3\|^2\le C W$，故空间递推及带内梯度界给
$$
 \|Db(X)\|_{\rm op}\le C V^{1/2-2\delta} W^{1/3},\qquad
 \|\partial_X W^{1/6}\|\le C V^{1/2-2\delta}.
$$
原流关于固定两单位热历史的 Cameron–Martin Lipschitz 界为 $C/\sqrt V$。条件 Gaussian 浓缩给出上述尾界，混合稳态初值即可。这一步只用空间递推提供的某个正指数。

## 2. 同一噪声下的归一割线

给定两初态 $X_{i,0}=q_i+Y$，$q_1>q_2$，$r=q_1-q_2$，且 $\|b(X_{i,0})\|\le M$。本节 $E$ 表示给定这对初态后使用相同新热噪声的期望。记
$$
 l_t+h_t=(X_{1,t}-X_{2,t})/r,\quad l_t=\int(X_{1,t}-X_{2,t})/r,\quad H_0 h_t=h_t,
$$
$$
 X_{c,t}=(X_{1,t}+X_{2,t})/2,\quad Y_{c,t}=H_0 X_{c,t},\quad
 D_t^*=X_{c,t}^2+(X_{1,t}-X_{2,t})^2/12,\quad
 W_t=-H_0 D_t^*/6,\quad \lambda_t=\int D_t^*/6-\beta .
$$
$D_t^*$ 是三次力的割线系数，区别于扩散常数。$l_0=1,h_0=0$。下标 0 在 $W_0,\lambda_0$ 上表示初值。令 $m=(q_1+q_2)/2$，则 $W_0=-(H_0 Y^2+2mY)/6$，$\lambda_0=A/6-\beta+(q_1^2+q_1q_2+q_2^2)/18$。不含噪声微分的精确方程为
$$
 \begin{aligned}
 \dot l_t&=-\lambda_t l_t+\langle W_t+2a K Y_{c,t},h_t\rangle,\\
 \dot h_t&=l_t W_t+H_0[(-9K+\beta) h_t-D_t^* h_t/6
                         +2a\nabla Y_{c,t}\cdot\nabla h_t] .
 \end{aligned}                                                       \tag{3}
$$
所有下式的误差一致于这对初态与 $r>0$。由[无对数配对式 (5)](NOLOG_ZH.md)，
$$
 \left|2a\int h_t\nabla X_{c,t}\cdot\nabla h_t\right|
       \le \tfrac1{12}\int D_t^* h_t^2+C\|h_t\|^2 .                  \tag{4}
$$
同理对完整割线，故 $0\le t\le1$ 时 $|l_t|+\|h_t\|\le C$ 逐路径成立。

对两份路径的任意固定次 $W^k$ 有 $\mathcal L W^k\le C_k W^k$，由[漂移矩证明第 2 节](SPATIAL_ZH.md)可得。因此 $\|b\|,\|X\|_4,\|PX^3\|$ 的任意固定次矩在此时间段一致有界。且
$$
 E\|X_{i,t}-X_{i,0}\|^2\le Ct,\qquad
 E\|X_{i,t}-X_{i,0}\|_4^4\le Ct .
$$
第二式用四次势的凸性余项，$E[Q(X_{i,t})-Q(X_{i,0})]=O(t)$，因为 $\mathcal L Q=4\langle P X^3,b\rangle+12D(\operatorname{rank}P)\|X\|^2$。同时 $\langle PX_{i,0}^3,E(X_{i,t}-X_{i,0})\rangle=O(t)$。因此上述场的四范数差在任意固定有限矩下趋零。特别地 $W_t-W_0$、$D_t^*-D_0^*$ 的空间二范数在这些矩下为 $o(1)$。

由 (3)、(4)，$\|h_t\|\le C\int_0^t\|W_s\|ds$，$|l_t-1|$ 也在任意固定有限矩中为 $O(t)$。再由平方能量，
$$
 E\int_0^t\int D_s^* h_s^2\,ds\le Ct^2,\qquad
 \int_0^t E\langle W_s,h_s\rangle ds\ge\tfrac12 E\|h_t\|^2-Ct^3 .     \tag{5}
$$
去掉 $l_s$ 的误差由 $l_s-1,h_s$ 各一份 $O(s)$ 支付。

对任意确定的带内非零模测试 $\phi$，只要 $\|\phi\|_4\le C$，有
$$
              E\langle h_t,\phi\rangle=t\langle W_0,\phi\rangle+o(t).
                                                                        \tag{6}
$$
对 (3) 第二行积分，三次项用 (5) 与 $E\int_0^t\int D_s^*\phi^2\,ds\le Ct$，得 $O(t^{3/2})$。主动项直接用 $\|\phi\|_4\|\nabla Y_{c,s}\|_4\|\nabla h_s\|$，积分为 $O(t^2)$。其余项已有一致估计。特别可取 $KY,(I-K)Y$，因为带内物理导数在四范数上一致有界。这里没有把 (6) 用于未知四范数的 $H_0Y^2$。

## 3. 只取足够的二阶正贡献

记 $f_i=b_q(X_{i,0})$，$\bar b_Y=(H_0 b(X_{1,0})+H_0 b(X_{2,0}))/2$，$n_V=D\operatorname{rank}P$。由 (3) 先得 $E l_t=1-t\lambda_0+O(t^2)$。更精确地，
$$
 E(\lambda_t l_t)=\lambda_0+t(c_\lambda-\lambda_0^2)+o(t),
$$
$$
 c_\lambda=\frac{\langle Y,\bar b_Y\rangle+n_V}{3}
           +\frac{(2q_1+q_2) f_1+(q_1+2q_2) f_2}{18}.
$$
验证时将 $\lambda_t$ 中的非零模部分写成
$(\|Y_{1,t}\|^2+\|Y_{2,t}\|^2)/12-r^2\|h_t\|^2/36$。
最后一项为 $O(t^2)$。其余项按 Itô 公式，非零模迹为 $(n_V-D)/3$，零模三项因共用噪声合计为 $D/3$。$\langle Y_{i,t},H_0 b(X_{i,t})\rangle$ 和 $f_i(t)$ 均为只含场、带内空间导数和空间积分的四次以内多项式，故由第 2 节的四范数连续性给一致 $o(1)$ 的漂移误差。另 $E|\lambda_t-\lambda_0|^2=o(1)$，与 $l_t-1$ 的乘积误差为 $o(t)$，得到所述结果。

在 (5) 对 $E\|h_t\|^2$ 用向量 $-jt(I-K)Y/6$ 作平方下界，$j=11/5$。用 (6) 得
$$
 E\|h_t\|^2\ge t^2 B_*+o(t^2),\qquad
 B_* =\frac{2j[C_3-C_K+2m(A-G)]-j^2(A-2G+L_2)}{36}.
$$
又 $E\langle K Y_{c,t},h_t\rangle=t\langle KY,W_0\rangle+o(t)$。代入 (3)，
$$
 E l_t\ge 1-t\lambda_0+\tfrac12 t^2
       [\lambda_0^2-c_\lambda+B_*+2a\langle KY,W_0\rangle]+o(t^2).     \tag{7}
$$
这个单侧式保留了真实非零模反馈的符号。

若沿一列初态 $q_1>q_2\ge.02$，$\lambda_0,f_2\to0$，且 (2) 的 $\epsilon\to0$，则方括号有严格正下界。取标量子列极限，$f_1-f_2=-r\lambda_0$，$q_2^2+A\le1.404$，$C_3=18aG+q_1q_2(q_1+q_2)\ge5.6G$。按[二阶割线第 2 节](../hidden/SHARED_ZH.md)的展开，
$$
 \langle Y,\bar b_Y\rangle=-9G+\beta A-
 (Q_Y+3m C_3+3\bar q^2 A)/18+a C_K/2,\qquad
 \bar q^2=(q_1^2+q_2^2)/2 .
$$
方括号乘 3 后与 $m$ 有关的 $m C_3/6-2amG$ 非负，$A-G\ge0$。故放宽得到
$$
 9G-4.189-.234A+Q_Y/18-.468|C_K|
        +j(5.6G-|C_K|)/6-j^2(A-G-.14)/12 .
$$
令 $R_*=Q_Y-A^2$，$d=9+5.6j/6+j^2/12$，$k=.468+j/6$。用
$k|C_K|\le d(G-.399)+k^2 R_* /(4d)$。剩余的 $A^2/18-(.234+j^2/12) A$ 在 $A\le1.404$ 上递减，
$R_*\ge (5.6\cdot.399)^2/(1.404-.85)$。代入得到严格下界 $>.017$，见脚本。此处只需初始方向 $(I-K)Y$ 的反馈。

## 4. 两个指定时刻的逐态结论

令 $D_t(X)=P_tq(X)-q(X)$，这里 $P_t$ 是完整原转移半群，$X_i=q_i+Y$。第 1 节的 $M$ 固定。存在 $\epsilon_0,t_0,c>0$ 及 $R_0$，使得对 $R\ge R_0$，所有 $q_1>q_2\ge.02$、$\|b(X_i)\|\le M$，且仅在 $q_2^2+A\le1.42$ 时要求 (2) 取 $\epsilon=\epsilon_0$，有
$$
 \boxed{\qquad
   \max_{s\in\{t,t^2\}}\frac{|D_s(X_1)-D_s(X_2)|}{r}
             +t^2 |D_t(X_2)|\ge c t^3,
      \qquad 0<t\le t_0 .\qquad}                                     \tag{8}
$$
这是一条初态确定、热噪声已积分掉的结论。若失败，可同时令 $\epsilon_0,t_0,c\downarrow0$、$R_0\uparrow\infty$，取违反 (8) 的序列。则 $|E l_t-1|+|E l_{t^2}-1|=o(t^3)$，$|D_t(X_2)|=o(t)$。用 $t^2$ 的一阶式得 $\lambda_0=o(t)$，故最终一定进入 $q_2^2+A\le1.42$ 的区域。由 $D_t(X_2)=t f_2+o(t)$ 得 $f_2=o(1)$，这一步只需第 2 节的场四范数连续性。于是 (7) 在时刻 $t$ 给严格正的二次增量，与 $E l_t-1=o(t^3)$ 矛盾。整个论证允许 $r$ 任意趋零。

给定 $Y$ 后独立抽两份 $q_i$ 再排序。对任意一个固定 $0<t\le\min(t_0,1,T/2)$，在 (8) 的适用区域上有
$$
 r^2\le C_{t,M}\sum_{i=1}^2\big(|D_t(X_i)|^2+|D_{t^2}(X_i)|^2\big),
$$
因为 $\|b(X_i)\|\le M$ 时 $r$ 也有固定上界。第 1 节的例外事件对 $E r^2$ 的贡献为 $o(1/V)$，由两份边缘四矩和排序前的并集界即可。[位移证明式 (3)](../analysis/SPEED_ZH.md)给 $U_T\ge c>0$，并控制右边的期望为 $O(U_T/V)$。又同一文的正偏置论证用 $E\fint_0^T q_t>.04$，给 $\Pr(q<.02)\le C U_T/V$，在 $\|b_i\|\le M$ 上 $r$ 有界，故这部分对二矩贡献也为 $O(U_T/V)$。于是 $2H/V=E r^2\le C U_T/V$。最后[原始增量界](../../collective_0101/analysis/RAW_ZH.md)用 $U_T\ge c$ 吸收常数，得到 (1)。

更精确地，令 $\bar D_T(X)=T^{-1}\int_0^T D_s(X)ds$。在 $q<.02$ 时 $\bar D_T(X)>.02$，直接用上面的概率控制便得
$$
 H+\Delta_{\{0\}}
 \le C_{t,T} V E_\mu\big[ D_t^2+D_{t^2}^2+\bar D_T^2\big].
$$
这里用 $H\ge c$ 吸收 $o(1)$ 和原始增量的加性常数。三个量都是给定同一个初态后的真实转移均值。该结论没有把它们或 $P_{\{0\}}^{\rm snap}$ 的体积增长预先指定为有界。
