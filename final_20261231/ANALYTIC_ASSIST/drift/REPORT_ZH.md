# 原 M1 的真实漂移增量与零模流上界

九小时计划 89f8fb41 的独立推导。承接 R63、R92、R98。原零场、原尖球、固定物理驱动、真实连续稳态。没有新增物理积分或接触确认集。本结果不决定深负质量区的临界性。

## 结论

记 $V=R^3$, $D=1/V$, $l=1+\log V$。对 $R\ge3$, $-.234\le\tau\le0$，实际全场漂移满足

$$
\mathbb E\|b(X_t)-b(X_0)\|^2\le C l^2 t,\quad 0<t\le1 .
$$

任一规范实 Fourier 坐标 $x_e=\langle e,X\rangle$（含零模 $q$），记 $s_e^2=\mathrm{Var}(x_e)$，完整稳态流速 $j_e=b_e-D\partial_e\log\rho$。则

$$
\|b_e\|_{L^2(\rho)}+\|j_e\|_{L^2(\rho)}
\le C s_e^{3/5} l^{2/5}.
$$

常数与 $R,\tau,e$ 无关。R92 给出 $O(s^{1/2}+V^{-1/2})$ 的零模流界。这里用真实过程的时间二阶展开取得 $5/2$ 阶余项，避开 R98 未闭合的 $\|L^3 q\|_2$。在以任意固定幂次变软的模上均有严格改进。

## 1　方程与矩

空间均按环面平均，$\nabla$ 表示物理导数，$\partial$ 表示场坐标微分。$P$ 为原半径 1 尖球，$K=-\Delta_x$，$N=\mathrm{rank}P$，$N/V=O(1)$。

$$
dX=b(X)dt+\sqrt{2D}\,dW,\quad
b=-\partial U+A,\quad
\partial U=9KX+\tau X+P X^3/18,\quad A=aP|\nabla X|^2,\quad a=.18\sqrt3.
$$

只对已带限的场用 $\|\nabla X\|_p\le C_p\|X\|_p$，由在单位球等于导数符号的光滑紧支撑乘子周期化得到。对尖球 $P$ 只用 $L^2$ 收缩。$\|\cdot\|$ 为空间 $L^2$ 或保留坐标欧氏范数。$L=b\cdot\partial+D\Delta_X$。固定有限 $R$ 的多项式计算可先截断，径向四次耗散给任意多项式矩，取期望后再作一致估计。

加常数令 $W_*=U+c_0\asymp1+\int X^4$, $W_*\ge1$。由 R92 的径向配对及 $\|A\|^2\le C W_*$，

$$
\|\partial U\|^2\ge c W_*^{3/2}-C,\quad
LW_*\le-\tfrac12\|\partial U\|^2+C W_*,
\qquad \|b\|^2\le2\|\partial U\|^2+C W_*.
$$

第一式由 $\langle X,\partial U\rangle\ge c W_*-C$ 及 $\|X\|^2\le C\sqrt{W_*}$ 得到。第二式用 $D\Delta_X U=O(1+\sqrt{W_*})$。用 $e^{\alpha V W_*}$ 测试，取 $0<\alpha<1/4$，除以 $\alpha V e^{\alpha V W_*}$ 后只多 $\alpha\|\partial U\|^2$。在 $W_*>M$ 右侧小于 $-1$，其余区域上界为常数。对指数作有界递增凹截断再取极限，得到

$$
\Pr(W_*>M+u)\le C e^{-\alpha V u},\quad u>0.
$$

特别地任意固定次 $W_*$ 矩一致有界。

## 2　从伴随度量控制前向漂移

$G_r=I-rK$, $H_r=G_r^{-1}$，$0<r\le1/8$。对 $v=H_r b$，$b=G_r v$。保留 R63 中的半份负梯度平方，得到

$$
\langle v,\partial b\,G_r v\rangle
\le C r^{-1}\|b\|^2-\tfrac1{12}\|Xv\|^2-\tfrac r{12}\|v\nabla X\|^2. \tag{1}
$$

确实，$\langle X^2 v,G_r v\rangle=\|Xv\|^2-r\|\nabla(Xv)\|^2+r\|v\nabla X\|^2$。乘积带宽为 2，且 $2|a|\|v\nabla X\|\|\nabla G_r v\|\le r\|v\nabla X\|^2/12+12a^2\|b\|^2/r$。这里必须用 $H_r b$，直接将伴随不等式用于前向 $b$ 会漏项。

设 $Y_r=1+\langle b,H_r b\rangle\asymp1+\|b\|^2$。基函数平方和与导数平方和给出
$D\|\partial b\|_{HS}^2\le C W_*$，
$D\Delta_X b=-(N/3V)X+2a(\mathrm{Tr}K/V)e_0$。因此

$$
LY_r\le C r^{-1}Y_r+C W_*-c(\|Xv\|^2+r\|v\nabla X\|^2),\qquad
D\|\partial Y_r\|^2\le C W_*Y_r .
$$

先固定 $r=1/8$。取 $L(W_*Y_r^p)$，$p\ge1$ 为任意固定整数。由 $LW_*\le-cY_r+C W_*$，交叉项绝对值至多
$C_p W_*^{1/2}Y_r^{p-1/2}(Y_r^{1/2}+W_*^{1/2})$。总和上界为
$-cY_r^{p+1}+C_p(1+W_*^2)Y_r^p$。Young 吸收后取稳态平均，得 $\mathbb E\|b\|^{2p+2}\le C_p$。再对任意上述 $r$ 取 $\mathbb E LY_r=0$，得

$$
\mathbb E\|X H_r b\|^2\le C/r,\qquad
\mathbb E\|(H_r b)\nabla X\|^2\le C/r^2. \tag{2}
$$

**回到真实 $b$。** 在 $[0,1/8]$ 取 $m=\lceil 2+\log V\rceil$ 个 Chebyshev 根
$r_i=(1-\cos\theta_i)/16$, $\theta_i=(2i-1)\pi/(2m)$。在 $0$ 处的 Lagrange 权满足
$|w_i|=\cot(\theta_i/2)/m\le C/i$，$r_i\ge c i^2/m^2$。对谱值 $k\in[0,1]$，截断 $(1-rk)^{-1}$ 的前 $m$ 项，再用多项式精确性，

$$
\big\|I-\textstyle\sum_i w_i H_{r_i}\big\|_{op}\le C (1+\log m)8^{-m}.
$$

$\|X\|_\infty+\|\nabla X\|_\infty\le C\sqrt V\|X\|$ 让余项在均方下有界。将 (2) 在空间和概率的联合 $L^2$ 中求三角和，分别为 $C\sum_i m/i^2$ 与 $C\sum_i m^2/i^3$，所以

$$
\mathbb E\|X b\|^2\le C l^2,\qquad
\mathbb E\|b\nabla X\|^2\le C l^4. \tag{3}
$$

## 3　真实漂移的时间增量

写 $M_t=\sqrt{2D}(W_t-W_0)$，$Z_t=X_t-M_t=X_0+\int_0^t b_u\,du$。噪声在每一点方差为 $2tN/V$。固定足够细的物理网格有 $O(V)$ 点，带限导数的 $L^\infty$ 界允许用两倍网格最大值控制连续上确界，故 $\mathbb E\|M_t\|_\infty^p\le C_p(tl)^{p/2}$，$\mathbb E\|M_t\|_4^4\le C t^2$。无需与 $b_t$ 独立。

令 $J(x)=x|x|$。逐点有
$|u-v|^4+(u-v)^2(u^2+v^2)\le C|J(u)-J(v)|^2$。对有限变差 $Z_t$ 作链式法则并用 (3)，

$$
\mathbb E\|J(Z_t)-J(X_0)\|^2
\le4t\int_0^t \mathbb E\|Z_u b_u\|^2du\le C l^2 t^2 .
$$

其中噪声乘积用 $\|M_u\|_\infty$ 与漂移四阶矩。因此 $\mathbb E\|X_t-X_0\|_4^4\le C l^2 t^2$。由平稳性任意两时刻同样成立。

设 $F(t)=\mathbb E\|b_t-b_0\|^2$，$B(t)=\int_0^t F(u)du$。平稳性给
$B(t)/2=\mathbb E\int_0^t\langle b_u,b_u-b_t\rangle du$。
分三项估计，所有界均对 $0<t\le1$。

1. $\partial U(Z_t)-\partial U(Z_u)$ 配对积分正好等于
$U(X_0)-U(Z_t)+\langle \partial U(Z_t),Z_t-X_0\rangle$。
二次项期望绝对值由 $\mathbb E\|Z_t-X_0\|^2\le Ct^2$ 控制，四次项由上面的 $J$ 增量控制，共 $O(l^2t^2)$。无需势函数凸。
2. 令 $C_u=\partial U(X_u)-\partial U(Z_u)$。有 $\mathbb E\|C_u\|^2\le C l u$，由三次展开、$W_*$ 矩和噪声上确界矩得到。具体对 $X_u^2M_u$ 用上确界，对 $X_u M_u^2$ 用 $\|X_u\|_4\|M_u\|_8^2$，后者的噪声空间矩由点值高斯加 Jensen 支付，$M_u^3$ 同理。对 $C_t-C_u$，先用 $b_u-b_0$ 配对，积分绝对值至多 $C\sqrt l\,t\sqrt{B(t)}$。剩下 $b_0$ 配对中，$\partial^2U(X_0)M_u$ 期望为零。余项写 $d_u=X_u-X_0$，除绝对常数和投影外只有
$X_0d_u M_u,d_u^2M_u,X_0 M_u^2,d_u M_u^2,M_u^3$。首项期望绝对值至多
$\|X_0b_0\|_{L^2(\rho;L^2)}(\mathbb E\|d_u\|^4)^{1/4}(\mathbb E\|M_u\|_\infty^4)^{1/4}\le C l^{3/2}u$，
这里 $\mathbb E\|d_u\|^4\le C u^2$ 由漂移四阶矩和噪声的空间 $L^2$ 矩给出。第二项用 $\mathbb E\|d_u\|_4^4$、$b_0$ 与 $M_u$ 的四阶矩，至多 $C l^{3/2}u^{3/2}$。其余三项由上述矩分别至多 $C l u,C l u^{3/2},C l^{3/2}u^{3/2}$（第三项可用 $\|b_0\|\|X_0\|\|M_u\|_\infty^2$）。故此部分积分为 $O(l^2t^2)$。
3. $A(X_u)-A(X_t)$ 的一次项正比于 $\nabla X_u\cdot\nabla(X_t-X_u)$。与 $b_u$ 配对后未来布朗增量均值为零，余下由 (3) 和 $\|\nabla b_v\|\le\|b_v\|$ 得 $C l^2(t-u)$。二次项由 $\mathbb E\|\nabla(X_t-X_u)\|_4^4\le C l^2(t-u)^2$ 得 $C l(t-u)$。

合并及 Young 吸收得 $B(t)\le C l^2t^2$。由 $F(t)\le2F(u)+2F(t-u)$ 在 $0<u<t$ 积分，得 $F(t)\le4B(t)/t\le C l^2t$。这是实际非平衡稳态结论。

## 4　从漂移到软坐标

对规范 Fourier 坐标，$\|e\|_\infty+\|\nabla e\|_\infty$ 一致有界。分部积分得
$\partial b_e=-(9K+\tau)e-P(eX^2)/6-2aP\nabla\cdot(e\nabla X)$。
故 $\|\partial b_e\|^2\le C W_*$ 且

$$
\mathbb E[\|\partial b_e(X_t)-\partial b_e(X_0)\|^2\|b_0\|^2]
\le C\mathbb E[(1+\|X_t\|_4+\|X_0\|_4)^2\|b_0\|^2\|X_t-X_0\|_4^2]\le C lt .
$$

另有 $\mathbb E[W_*(X_t)\|b_t-b_0\|^2]\le C l^2t+C e^{-cV}$，用第一节指数尾在固定 $M+1$ 截断即可。$D\Delta_X b_e$ 是仿射函数，增量均方 $O(t)$。因此 $L b_e=\langle\partial b_e,b\rangle+D\Delta_X b_e$ 满足

$$
\|P_t L b_e-L b_e\|_{L^2(\rho)}\le C(l\sqrt t+e^{-cV}).
$$

此处 $P_t$ 是实际半群。两次积分，$f=x_e-\mathbb E x_e$，得
$P_t f=f+t b_e+t^2 L b_e/2+O_{L^2}(lt^{5/2}+t^2e^{-cV})$。
对 $(-3f+4P_t f-P_{2t} f)/(2t)$ 用收缩，故
$\|b_e\|_2\le C(s_e/t+l t^{3/2}+t e^{-cV})$。取 $t=(s_e/l)^{2/5}$（上限 $1/2$）。因 $\mathbb E[f b_e]=-D$ 且 $\|b_e\|_2\le C$，有 $s_e\ge c/V$，指数小项可吸收。最后，方向平移的真实末端 score 恒等式（R31，线性斜坡，时间 1）和 $\mathbb E\|\partial b\,e\|^2\le C$ 给 $D\mathbb E|\partial_e\log\rho|^2\le C$。边缘分部积分再给 $s_e\ge c/\sqrt V$，故 $D\|\partial_e\log\rho\|_2\le C/\sqrt V$ 并入主界。

## 5　对临界判定的作用与限制

对 R93 紧窗、$s^2\asymp R^{-1-\eta}$，若 $|\mathbb E q|=O(s)$ 且两项真实条件能量波动 RMS 均为 $O(V^{-1/2})$，则 R91 的高带 $qA$ 试探流修正满足

$$
|J_{qA}|\le C l^{2/5} V^{-1/2}s^{-12/5}
=O\left(l^{2/5}R^{-3/10+6\eta/5}\right).
$$

故其必消失区间由 $\eta<1/5$ 提到 $\eta<1/4$，无需 R100 的短时曲率假设。

现在撤去上述条件能量自平均假设，保留 $|\mathbb E q|=O(s)$、R93 的非退化紧窗和 R100 的高块设定。代入 R100 式 (1)，若 $|J_{qA}|$ 沿子列保持正下界且 $\eta<1/4$，则该子列每个足够大的尺寸至少满足以下之一（可再取子列固定分支）

$$
\bar d\gtrsim V s^{24/5} l^{-4/5},\qquad
M_1+s^2 M_2\gtrsim s^{12/5}l^{-2/5}.
$$

对原零场不能默许 $|\mathbb E q|/s$ 有界。若无此条件，应在 R96 的 $f_\perp$ 中保留 $q/s$，或将 $3qA$ 拆成 $3(q-\mathbb E q)A+3(\mathbb E q)A$。前一项用同一高带试探、同一 $\lambda_k(q)$，其导数系数为 $h+Zh'$ 和 $h(q-\mathbb E q)q/3$（略去符号），后一系数为 $O(s)$，故中心化项仍满足上述自平均推论。若对中心化项作熵二分，须将背景项替换为 $M_1+s M_2$。剩余的均值乘能量项不享受此结论。这里没有对 $C,G$、交互残差或完整反馈作消失断言。

任一软模 $e$ 的真实增量满足
$\|x_e(t)-x_e(0)\|_2\le C t s_e^{3/5}l^{2/5}+\sqrt{2Dt}$，但这只限制非常短时的变化，不能代替 $z$ 的独立测量。全临界族、固定负质量的联合切向隙、$J^2/Jp$ 和真实相机标度均未由本引理决定。
