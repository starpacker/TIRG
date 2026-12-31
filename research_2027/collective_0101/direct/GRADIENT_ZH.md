# 一处频带缺失如何强制全部宏观梯度消失

原三维 M1，固定驱动 $a=.18\sqrt3$，$0\le\beta=-\tau\le.234$，真实尖球与稳态。这里直接处理原易感度的整个梯度响应，不用两解差的有界放大、长时慢化或标准化分布假设。结果有两个层次。任一固定开频窗缺少宏观响应，便会迫使**全部内部频窗**都失去这种响应。若零模响应保留固定比例，则**任意正密度模集合**都必须分担梯度能量，包括随盒变化的交错频点集。关键是对任意频点集合用凸多面体的活跃约束控制 Hessian 的有效秩，从而避免对不规则 Fourier 投影要求空间乘子界。

第 6 节把结果推广到任意长的真实时间读出。一个直接的物理推论是，如果零频响应达到了谱功率平方根的量级，那么每一类占正比例的独立热源都承载不可替代的长时预测信息。

## 1. 精确陈述

记 $V=R^3,\ D=1/V,\ \sigma=\sqrt{2D}$，$K=-\Delta$。空间积分为边长 $2\pi R$ 盒上的概率 Haar 测度，$P$ 保留 $|k|\le1$。任取单位实线性读出 $f=\langle e,X\rangle$，$P_t$ 是真实转移半群。设
$$
 U_t=\partial_X P_t f,\qquad H_t=\sigma\partial_X^2 P_t f,\qquad
 [F]=\int_0^\infty E_\mu F_t\,dt,\qquad
 I=[\|U\|^2]=\tfrac12 V\operatorname{Var}_\mu f .
$$
取 $I\to\infty$ 的任意大盒序列。$\|\cdot\|$ 表示空间二范数，张量用 Hilbert–Schmidt 范数。对实偶光滑 Fourier 乘子 $S$，定义
$$
          m(S)=I^{-1}[(\textstyle\int |SU|dy)^2].
$$
这里宏观部分指空间一范数能量，允许另外有占据体积比例趋零的高峰。

**结论 A。** 若某个支撑紧含于开单位球、非恒零的固定乘子 $S$ 有 $m(S)\to0$，则对每个支撑紧含于开单位球的固定乘子 $S'$ 均有 $m(S')\to0$。因此某一内部频窗保留宏观部分将迫使每个内部频窗都保留宏观部分。

**结论 B。** 若
$$
 \liminf I^{-1}[|\langle 1,U\rangle|^2]>0,                            \tag{1}
$$
则对每个固定 $\rho>0$，
$$
 \boxed{\quad
 \liminf_{R\to\infty}\ \inf_{B=-B,\ |B|\ge\rho V}
                 \frac{[\|P_B U\|^2]}I>0 .\quad}                      \tag{2}
$$
$B$ 可为原球内任意确定的实对称频点集合。按功率排序，除至多 $\rho V$ 个频点，逐点时间积分的实际灵敏度平方均至少为 $c_\rho I/V$。条件 (1) 弱于要求有固定比例的**平均**零模响应，因为此处在求稳态平均之前就取了平方。一般线性读出均可检验 (1)，尤其包括 $f=q=\int X$。

## 2. 把整个归一响应搬到固定长度的真实转移上

取 $G=I_{\rm id}-.12K$，$I_{\rm id}$ 是单位算子，$J=Db(X)$，记
$$
 \mathscr D(u)=\beta\|u\|_G^2-\langle Gu,J^\top u\rangle .
$$
沿用[主动张量证明](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_hypo/ACTIVE_TENSOR_ZH.md)第 2、3 节。$\mathscr D$ 控制 $\|Xu\|^2+\|u\nabla X\|^2$，$\mathscr D_2(H)$ 为对张量两槽的相应耗散求和。若
$$
 \mathcal F(u)[v,w]=\sigma\int u(-Xvw/3+2a\nabla v\cdot\nabla w)dy,
$$
则由该文 (2)–(4) 及同一第二阶能量式得
$$
 [\mathscr D(U)+\|H\|^2+\|\mathcal F(U)\|^2+
           \mathscr D_2(H)+D\|\partial_X H\|^2]\le C (I+1).
$$
这里不需要该文小 Hessian 假设。确实第二阶式右端至多
$C[\|H\|^2+\|\mathcal F(U)\|^2]$，首端 $H_0=0$。该文 (6) 的尾界也无需此假设，给
$$
  [\mathbf1_{\|X\|^2>M}\|U\|^2]\le C(I+1)/M.                          \tag{3}
$$

在 $t\ge1$ 和初态 $x$ 上用次概率测度
$$
 I^{-1}r^2 \mathbf1_{\|x\|^2\le M}\,\mu(dx)dt,\qquad r=\|U_t(x)\|.
$$
随后从 $x$ 按原动力学运行一单位时间，记整套平均为 $E_*$。$M$ 先固定。$r=0$ 的零质量部分舍去。定义沿路径的
$$
 u_s=U_{t-s}(X_s)/r,\qquad h_s=H_{t-s}(X_s)/r,\qquad 0\le s\le1.
$$
因此 $\|u_0\|=1$。真实反向梯度方程沿正向轨道给出
$$
 du_s=-J^\top u_s ds+h_s\,dW_s,\qquad
 dh_s=-\big[(J^\top_1+J^\top_2)h_s+\mathcal F(u_s)\big]ds+d\mathcal M_s.  \tag{4}
$$
二次变差矩可积，因上述 $\partial_X H$ 的能量界。定义中分母平方恰好与初态权抵消。丢掉初态限制再用平稳性和时间平移，得到
$$
 \sup_{0\le s\le1} E_*
 \big(\|u_s\|^2+\mathscr D(u_s)+\|h_s\|^2+\mathscr D_2(h_s)\big)\le C .
                                                                         \tag{5}
$$
同理若 $m(S)\to0$，则 $\sup_s E_*\|S u_s\|_1^2\to0$。若 $[\|P_B U\|^2]/I\to0$，则 $\sup_s E_*\|P_B u_s\|^2\to0$。在真实场上用 $\mathcal L\|X\|^2\le C-c\int X^4$，得
$$
 \sup_s E_*\|X_s\|^2+\int_0^1 E_*\int X_s^4dy\,ds\le C_M.               \tag{6}
$$
这一条用的是压住初态半径后的原单位转移。因此没有将无权稳态矩直接用于梯度选择后的场。由 (5)、(6)，
$$
 \sup_s E_*\big(\|X_s\|\|X_s u_s\|+\|u_s\nabla X_s\|+\|u_s\|\big)
              \le C_M .                                              \tag{7}
$$

## 3. 频窗缺失意味着相应 Hessian 只剩低秩部分

下列算子 $S$ 取两种之一。第一种是固定光滑内窗，假设 $m(S)\to0$。第二种是任意频率投影 $S=P_B$，假设 $[\|P_B U\|^2]/I\to0$。下面证明在 $d\lambda=ds\,d\mathbb P_*$ 下，$S h$ 可分成误差与低秩两部分，
$$
 S h=E_1+E_2,\qquad
 \int\|E_1\|^2d\lambda=o(1),\qquad
 \int\frac{\operatorname{rank}E_2}{V}d\lambda=o(1),\qquad
 \int\|E_2\|^2d\lambda\le C .                                         \tag{8}
$$
左乘表示仅作用在一个槽上。

在物理空间取均匀周期网格 $y_i$，每轴点数大于 $4R+1$ 且至多 $5R+3$。总数 $n\asymp V$，保留场的离散平方平均与原空间平方平均严格相等。对保留场 $z$ 有
$$
 \max_y |z(y)|+\max_y|\nabla z(y)|\le C\max_i|z(y_i)|,\qquad
 n^{-1}\sum_i |z(y_i)|\le C\|z\|_1 .
$$
证明取等于 1 于单位球、支撑在半径 1.5 内的固定光滑乘子。它的核与一阶导数的空间绝对积分及任意平移的离散绝对平均均一致有界，由快速衰减核的周期化得到。用核从网格重建场及梯度时因网格足够密没有混叠，给第一式。从连续卷积读出网格值给第二式。

**光滑窗情形。** 对 $z=S u_s$ 用网格平均的凸函数
$$
 F(z)=n^{-1}\sum_i\sqrt{\delta^2+z(y_i)^2}.
$$
该函数对真实 $u_s$ 的梯度及其空间一阶导数的上确界一致有界，因为是光滑核作用于有界网格值。由 (7) 控制 (4) 的漂移配对，再用 $F(z)\le\delta+\|z\|$ 及 Itô 公式，得到
$$
 \int \frac1n\sum_{i:\ |z(y_i)|\le\delta}
               \|(S h)(y_i,\cdot)\|^2 d\lambda\le C_M\delta .
$$
这里每个网格行是噪声槽上的向量，使用标量二阶导数在区间内至少为 $1/(2^{3/2}\delta)$。其余行比例的积分至多 $C\delta^{-1}\int\|z\|_1 d\lambda=o(1)$，固定 $\delta$ 先取极限。对网格行按此拆分，再用采样等距的伴随还原，范数不会增加，秩不增。对角选取 $\delta\downarrow0$ 即得 (8)。

**任意频率集合情形。** 对 $z=P_B u_s$ 在实子空间 $E=\operatorname{Ran}P_B$ 中取
$$
 F(z)=\max_{g\in E,\ |g(y_i)|\le1}
             (\langle g,z\rangle-\delta\|g\|^2/2).
$$
梯度是 $z/\delta$ 到所述凸多面体的最近点投影 $g_z$，属于 $E$，且其空间上确界和梯度一致有界。故对原 $u_s$ 求导也有同样界，无需 $P_B$ 的空间乘子界。几乎处处的 Hessian 为 $\delta^{-1}(I_E-\Pi)$，$\Pi$ 是活跃约束法向量张成空间的正交投影。因为在每个面的投影区域内部，最近点等于到其仿射包的正交投影，区域边界仅有限个低维面。又
$$
 \operatorname{rank}\Pi\le\#\{i:|g_z(y_i)|=1\}
 \le n\|g_z\|^2\le n\|z\|^2/\delta^2 .
$$
在 $E$ 内先以半径 $\eta$ 光滑概率核卷积。Hessian 中的 $\Pi$ 换成平均 $A_z$，其中
$0\le A_z\le I_E,\ \operatorname{tr}A_z\le 2n(\|z\|^2+\eta^2)/\delta^2$。梯度仍在凸集内。由 (4)、(7)、$0\le F(z)\le\|z\|$，对光滑函数的 Itô 公式给
$$
 \int \|(I_E-A_z)^{1/2}P_B h_s\|^2d\lambda\le C_M\delta\qquad(\eta\le1).
$$
把 $A_z$ 特征值大于 $1/2$ 子空间上的投影部分作为 $E_2$，其秩至多 $2\operatorname{tr}A_z$，其余作为 $E_1$。选 $\delta\downarrow0$ 足够慢，$\eta=\delta^2$，即得 (8)。

## 4. 两个槽都取缺失频带，真实线性漂移不能抵消相应的张量源

令 $T$ 是起点可测、随后冻结的实对称张量，$\|T\|_{\rm op}\le C/\sqrt V$。注意 $S h$ 的第二部分在上述两种构造中均为 $E_2=A S h$，其中 $\|A\|_{\rm op}\le1$。由 (8) 及 $|\langle T,E_2\rangle|\le\|T\|_{\rm op}\sqrt{\operatorname{rank}E_2}\|E_2\|$，有
$$
 \int|\langle S T S,h\rangle|\,d\lambda=o(1).
$$
更强地，
$$
 \int|\langle S T S,(J^\top_1+J^\top_2)h\rangle|\,d\lambda=o(1).        \tag{9}
$$
两槽对称，只需估计 $\langle J S T,h S\rangle$。写 $G_0=S T$。$G_0$ 的每个空间点值及其空间一阶导数视为另一槽的向量，长度都至多 $C$，因点值泛函及导数的长度为 $O(\sqrt V)$。故
$$
 \int\|J G_0\|^2d\lambda\le C\int(1+\|X\|_4^4+\|\nabla X\|^2)d\lambda
                  \le C_M .
$$
这已处理 $E_1^\top$。对 $E_2^\top=h S A^\top$，用
$$
 Jg=(-9K+\beta)g-P(X^2 g)/6+2aP(\nabla X\cdot\nabla g).
$$
在三次项中将乘子限制到 $|X|\le L$，在主动项中限制到 $|\nabla X|\le L$，连同线性项得到的 $J G_0$ 部分其算子范数至多 $C_L/\sqrt V$，故由 (8) 配对趋零。在余下三次项中将一个 $X$ 放在 $E_2^\top$ 一侧，其平方积分至多 $C\int\|X h\|^2d\lambda\le C$，因右乘 $S A^\top$ 有界，见 (5)。另一侧的平方积分至多 $C L^{-2}\int\|X\|_4^4d\lambda$。主动项余量由 $\int\|\nabla X\|_4^4d\lambda\le C_M$ 同样处理，此式来自固定带宽平滑延拓。这里在空间配对中可移掉 $P$，因为 $E_2^\top$ 的第一槽在球内。送 $L\to\infty$ 得 (9)。

以 $S T S$ 测试 (4) 的第二式，对任意固定、光滑且支撑紧含于 $(0,1)$ 的时间权 $\omega$ 取期望及分部。初态后 $T$ 固定，鞅均值为零，得到
$$
       \int \omega(s)\langle S T S,\mathcal F(u_s)\rangle
                  \,d\lambda=o(1).                                  \tag{10}
$$
虽然 Hessian 能量可能集中于稀少的场点或方向，上述有效秩论证使这些部分对特定张量的贡献仍然消失。

## 5. 不同分拆消掉同一个三次力

写 $S(p)$ 为乘子符号。按复 Fourier 基用 $e_{-p},e_{-j}$ 计算双线性型，令 $q=p+j$，$t=p\cdot j$。第 (4) 式的真实源为
$$
      -\sigma\widehat{Xu}(q)/3 -2a\sigma t\,\widehat u(q).
$$
对同一 $q$ 令
$$
 W(p,q)=S(p)^2 S(q-p)^2,\quad
 m_q=\frac{\sum_p W(p,q)t}{\sum_p W(p,q)},\qquad
 d_q=\sigma^2\sum_p W(p,q)(t-m_q)^2 .
$$
只在下述 $d_q$ 一致离零的集合使用这些系数。给定实偶目标乘子 $S'$，令 $\zeta(y)$ 为起点已知、绝对值至多 1 的实空间函数，取
$$
 T_{p,j}=
 -\frac{\sigma S'(q)}{2a d_q}\, S(p)S(j)(t-m_q)\widehat\zeta(q),
                                                                    \tag{11}
$$
在 $S'(q)=0$ 时直接取 0。此张量对称且满足实共轭条件。于是逐态
$$
             \langle S T S,\mathcal F(u)\rangle=\langle\zeta,S'u\rangle .
                                                                    \tag{12}
$$
三次项的系数和为零，主动项的系数和由 $d_q$ 归一到 1。

* 对光滑 $S$ 取 $O=\{p:S(p)\ne0\}$，令 $S'$ 为支撑紧含于 $(O+O)\cap\{|q|<1\}$ 的任意实偶光滑乘子。对其中每个 $q$，分拆有非空开集且 $t=p\cdot(q-p)$ 在该开集不恒定。Riemann 和在紧集上连同每一阶导数一致收敛，故 $d_q$ 一致离零，$S'(q)/d_q$ 及 $m_q S'(q)/d_q$ 的光滑延拓有任意固定阶一致导数界。式 (11) 的算子范数至多 $C\sigma$。具体地，把 $S'/d$ 与 $m S'/d$ 分别作用到 $\zeta$ 得上确界一致有界的空间函数，由光滑核的空间一范数界即可。其在频率 $p+j$ 的系数矩阵是乘法算子复合反射，算子范数受空间上确界限制，附带的 $S(p),S(j),p\cdot j$ 可分别在两个槽使用有界乘子。
* 对 $S=P_B$ 取 $S'$ 为仅保留零模的投影。此时 $q=0$，$j=-p\in B$，$t=-|p|^2$，$d_0$ 一致离零。确实在单位球内任意宽度 $2\delta$ 的平方半径区间所含格点数至多 $C(\delta+1/R)V$，由每点套格距小立方体并取体积得到。取 $\delta$ 充分小，$B$ 至少半数格点与 $B$ 的平方半径均值相差至少 $\delta$。此时 (11) 是有界系数乘 $\sigma$ 的反对角矩阵，同样满足所需算子范数。

在 (12) 中取 $\zeta=\operatorname{sign}(S'u_0)$。由 (7) 及 $S'\zeta$ 的空间函数与梯度一致有界，(4) 第一式给
$$
 |E_*\langle\zeta,S'(u_s-u_0)\rangle|\le C_{M,S'}s .
$$
先在 (10) 取任意固定小的时间段 $(b,2b)$ 内非负光滑概率密度，再令 $b\downarrow0$，可得 $E_*\|S'u_0\|_1\to0$。因 $\|u_0\|=1$，平方平均也趋零。将初态的权还原，由 (3) 令 $M\to\infty$，并用流导数界去掉 $0\le t\le1$ 的有界能量，得到 $m(S')\to0$。

光滑情形下 $O$ 对称、非空且开，$O+O$ 包含零的一个邻域。故可先选 $S'$ 在小球内处处非零，随后用同一结论每次把可达小球扩大至原半径的 $3/2$ 或任意严格小于 1 且小于两倍半径的值。有限次后可达任意给定内部紧支撑，证明 A。任意频点集情形直接同 (1) 矛盾，证明 B。

## 6. 任意时间核、不可替代的噪声与零频极限

取实紧支撑分段光滑时间核 $w$，$\int_{\mathbb R}w^2=1$，允许支撑和形状随盒变化。在双边真稳态上记
$$
 F_w=\int_{\mathbb R} w(s)(f(X_s)-E_\mu f)ds,\qquad
 U_t=\int_t^\infty w(s)\partial_X P_{s-t} f\,ds,\quad
 H_t=\sigma\partial_X U_t .
$$
下文方括号的时间积分改成全实轴。则
$$
            I_w=[\|U\|^2]= V\operatorname{Var} F_w/2 .
$$
上述结论 A、B 对 $I_w\to\infty$ 同样成立。这里 $U_t$ 指当前微观态到此后整段读出的预测梯度。证明如下。

先在固定盒上取支撑前时刻 $-L$。对条件期望鞅有
$$
 F_w=E[F_w\mid X_{-L}]+\sigma\int_{-L}^\infty\langle U_t(X_t),dW_t\rangle .
$$
首项二范数随 $L\to\infty$ 趋零，由固定盒的中心半群收敛，故等距给出 $I_w$。由时间卷积的 Young 不等式，固定盒上 $U,H$ 以及第 2 节第一条能量式内各平方项都可积。确实这些量是对原瞬时读出梯度、Hessian 或其线性变换作时间卷积，$\|w\|_1$ 固定盒有限。故全时间积分可以选取首端趋负无穷、末端趋正无穷使能量端点消失。

沿 $X_s$ 改取 $u_s=U_{t+s}(X_s)/r,\ h_s=H_{t+s}(X_s)/r$，$r=\|U_t(x)\|$，$t$ 遍历全实轴。第 (4) 式第一行只添漂移 $-w(t+s)e/r$，第二行不变，因为读出线性。对第一阶平方能量重新积分，新增项绝对值至多 $C\sqrt{I_w}$，由 $\|w\|_2=1$。第二阶能量界原样成立。带初态截断的尾界 (3) 也不变，因其中乘子在 $[0,1]$，新增项仍至多 $C\sqrt{I_w}$。具体地可照[所引尾界第 3 节](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_hypo/ACTIVE_TENSOR_ZH.md)取 $\varphi_M(\|X\|^2)$，使 $\mathcal L\varphi_M\ge cM^{-1}\int X^4\mathbf1_{M\le\|X\|^2\le2M}-C/M$，$\|\partial\varphi_M\|\le C/\sqrt M$。对 $\varphi_M\|U_t\|_G^2$ 的全时间稳态导数积分，乘子与范数的交叉扩散由一阶能量界控制，即得 $[(\mathcal L\varphi_M)\|U\|_G^2]\le C(I_w+1)$。每个壳内 $\int X^4\ge M^2$，逐个倍增壳求和即为 (3)。在新的 $E_*$ 下，$\sup_s E_*|w(t+s)/r|^2\le1/I_w$。所有第 3 至 5 节中的有界梯度配对因而只改变 $o(1)$。这证明推广。

令 $\mathcal W_{B^c}$ 表示所有 $B$ 外原始热驱动的完整增量历史。真实过程是由全部噪声与过去状态驱动，给定仅部分噪声没有暗含当时微观态。对任意正密度 $B$，
$$
 \frac{E\operatorname{Var}(F_w\mid\mathcal W_{B^c})}
      {\operatorname{Var} F_w}
 \ \ge\ \frac{[\|P_B U\|^2]}{I_w}.                                  \tag{13}
$$
因上式的全轴鞅表示中 $B$ 内那部分与其余部分正交，也与 $\mathcal W_{B^c}$ 上任何平方可积变量正交。后一条先对有限区间内的外部 Brownian 增量泛函作鞅表示，再用稠密性。即便条件记录包括某个支撑前时刻 $-L$ 的真初态以及此后全部外部热增量，仍有只把右边时间积分截在 $-L$ 以后的版本。对瞬时读出 $f(X_0)$ 同理用 $U_{-t}=\partial P_{-t}f$（$t\le0$，此处下标表示剩余时长）及支撑前的极限。

所以在 (1) 下，即使已知其余所有原噪声的整段历史，遗漏任一正密度噪声集合也不能将读出预测的相对均方误差压到零。该结论涉及真实外部热噪声，与观察场变量的历史是两种不同的信息。

**实际零频版本。** 对 $f=q$ 取 $w=\mathbf1_{[0,L]}/\sqrt L$，定义
$$
 Z=V\int_0^\infty\operatorname{Cov}(q_t,q_0)\,dt,\qquad
 R_0=\int_0^\infty E_\mu\langle 1,\partial P_t q\rangle\,dt .
$$
采用[原时钟](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/CLOCK_GAP_ZH.md)的固定盒积分约定，$Z=\chi_q T_q$。先在每盒送 $L\to\infty$，有
$$
 I_w\to Z,\qquad
 [|\langle1,U\rangle|^2]\ \ge\
 \left(\int_0^L(1-t/L) E_\mu\langle1,\partial P_tq\rangle dt\right)^2
 \longrightarrow R_0^2
$$
其中箭头只指右端，第一步用时间 Cauchy 测试 $w$。若 $Z\to\infty$ 且 $\liminf R_0^2/Z>0$，则
$$
 \liminf_{R\to\infty}\ \inf_{B=-B,\ |B|\ge\rho V}
 \liminf_{L\to\infty}
 \frac{E\operatorname{Var}(F_w\mid\mathcal W_{B^c})}
      {\operatorname{Var} F_w}>0 .
$$
否则逐盒选取任意充分大的违规时长，同 (2)、(13) 矛盾。特别地，若 $\chi_q$ 发散且涨落响应比 $|R_0|/\chi_q$ 一致离零，那么要让某个正密度热浴对长窗读出的相对预测误差消失，就必须沿对应序列有 $T_q/\chi_q\to\infty$。以上推论没有把静态涨落响应等式或某种时间指数代入物理前提。

## 7. 物理边界

这给出全稳态时间积分的限制。若原 $q$ 的灵敏度在自身方向保留固定比例，它就需要随全场变化的广泛响应，不能只靠一组配合良好、但数量相对于体积趋零的模来补足其余部分。即使 (1) 不满足，只要某个光滑内部空间分量保持宏观部分，每一个内部开频窗都必须响应。另一种可能是所有光滑内窗都由空间上越来越集中的梯度承担，使一范数贡献相对二范数消失。上述定理没有排除这种集中，也没有把多频响应代价证明到足以耗尽负质量预算的程度。这里既没有作物理积分，也没有给出 Gate D 终局裁决。
