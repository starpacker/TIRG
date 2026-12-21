# 有限时距反演差的重排和时间卷积

原三维有限盒连续稳态下，利用反演差把单缺陷的求导移到相机多项式，并在双缺陷上保留一个偶时间卷积，可以进一步限制整个五帧暴露。换号积分仍允许在某些时间频率上放大。只要求各支分别满足现有矩上端与时间平稳性，不能靠这些卷积单独判号。

## 1　两段真实半群的重排

符号沿用 [原中帧](../MIDPOINT.md) 和 [整体价格](../a_global/PROOF.md)。记 $P_t^\pm$ 为物理时间 $ht$ 的正、反半群，$P_t=P_t^+$，$h=.004$，$v=B-\nabla\log\mu$。$\sigma_l$ 为单项式 l 各腿 $q_i=K_i+2.974$ 之和。定义
$$
 D_l=Ll+\sigma_l l,\qquad V_l=v\cdot\nabla l,\qquad D_l^-=D_l-2V_l.
$$
此处 L 的单位是物理时间的倒数。$f=(a,d,ad,d^2)$，$a=X_{100}$、$d=X_{-1,-1,0}$、$c=X_{120}$。以下对 $(f_i,g,f_j;k)=(a,cd,d;3),(ad,c,d;1),(a,c,d^2;1)$ 以及交换 i,j 且 k 变号的三行求和，最后取实部。同组腿没有反向配对，故 $D_l,V_l$ 都是逐腿替换之和。显式保留 d 的重复次数。

令 $x=h\sigma_{f_i},y=h\sigma_{f_j}, H=g f_j,z=x-h\sigma_H$。齐次解与缺陷的分离是精确的
$$
 U^\pm_i(u)=\frac{P^\pm_u f_i-f_i}{uh}
 =-\sigma_{f_i}\phi(ux) f_i+u^{-1}\int_0^u e^{-x(u-t)}P_t^\pm D_{f_i}^\pm dt,\qquad
 \phi(x)=(1-e^{-x})/x.
$$
正向和反向均从真实稳态开始，$D_l^+=D_l$。代入
$F=E O_\Sigma/h^2=-\sum(k/6)W_{uw}\mu[U_i^-(u)g U_j^+(w)]$，$W=((6,-4,1),(-4,1,0),(1,0,0))$。纯齐次项因反对称性消去。写
$$
 B(t,s)=\sum_{u>t,w>s}\frac{W_{uw}}{uw} e^{-x(u-t)-y(w-s)},
 \qquad A(t)=\int_0^3 B(t,s)\,ds .
$$
所有未另限的变量 t,s 在 $[0,3]$ 积分。记 $\bar P_s=(P_s+P_s^-)/2$，简写 $D_i=D_{f_i}$ 和 $V_i=V_{f_i}$。则 F 是以下四项按 $k/3$ 加权的和
$$
\begin{aligned}
 C_0&=-\sigma_{f_j}\int A(t)\,\mu[V_i P_tH]\,dt,\\
 C_1&=h\sigma_{f_j}\int A(t)\int_0^t
   \mu[(P_rD_i)\,v\cdot\nabla P_{t-r}H]\,dr\,dt,\\
 C_{VD}&=\iint B(t,s)\,\mu[(P_t^-V_i)g(P_sD_j)]\,dt\,ds,\\
 C_{DD}&=h\iint B(t,s)\int_0^t
   \mu[(v\cdot\nabla P_{t-r}D_i)P_r(g\bar P_s D_j)]\,dr\,dt\,ds .
\end{aligned} \tag{1}
$$

推导使用 $\mu H(P_t^--P_t)D_i=\mu D_i(P_t-P_t^-)H$ 和
$$
 P_t-P_t^-=2h\int_0^t P_r^-(v\cdot\nabla)P_{t-r}\,dr .
$$
故 $C_1$ 对 H 求导，避免对力求导。两个 D 的项必须先加全六行。以左右交换同时换 t,s，$B_{ij}(t,s)=B_{ji}(s,t)$，故
$$
 \sum k\iint B\,\mu[(P_t^-D_i)g(P_sD_j)]
 =\sum k\iint B\,\mu[((P_t^--P_t)D_i)g(\bar P_sD_j)] .
$$
右端展开后的两项同向传播均消去，剩余两项相等。于是得到 $C_{DD}$，此处仍需力的一阶导数。仅需正向一阶切流，反向半群只做条件期望。正则性、可积性及条件路径表示同[原流证明](../current/PROOF.md)。对真实可逆过程 $v=0$，四项逐项消失。[test.py](test.py) 的独立有限环链改用离散变常数式，每段用有理数等比和，检验正、反偏置和零偏置。它是代数审查。

## 2　减去原点与签名时间积分

$P_tH=e^{(z-x)t}H+h\int_0^t e^{(z-x)(t-r)}P_r D_H dr$。首项减去原点后沿用原六行有符号合并的 [delta](../a_global/checked.json) 上端。次项先在固定 r 上积分，实际要支付的面积为
$$
 \int_0^3 \left|\int_r^3 A(t)e^{(z-x)(t-r)}dt\right|dr .
$$
$C_1$ 的面积 $\int |A(t)|t dt$ 直接用原 kernel 第二列。$C_{VD}$ 减原点还须付原点非线性项。相同的 $v_d D_d$ 先消去，只余
$2\mu[cd(v_aD_d-v_dD_a)]$，用同刻 $\|D_d cd\|_2,\|D_a cd\|_2$ 分别与速度二范相乘。$C_1,C_{DD}$ 在原点没有贡献。

令 $m=\lfloor t\rfloor,n=\lfloor s\rfloor$，$B=C_{mn}e^{x(t-m)+y(s-n)}$。则 $A(t)=b_m e^{x(t-m)}$，$b_m=(\sum_n C_{mn})(e^y-1)/y$。令 $j=\lfloor r\rfloor$，上述内积分在当前格为
$b_j e^{x(r-j)}(1-e^{z(j+1-r)})/(-z)$，在后续格 m 为
$b_m e^{-(x-z)(m-r)}(1-e^z)/(-z)$。对 r 的每个单位格作 32 等份，用两端点按因子单调性围住各项，带符号相加后取绝对值。该分格只对已知标量核求界。

## 3　稳态平移的频率控制

对三实数 $a,b,c$ 置 $w(t)=e^{x(t-m)}(a,b,c)_m$，$0\le t<3$。算子 $T=\int w(t)P^\pm_tdt$ 在任意 $L^p(\mu)$ 上都由 $\|w\|_1$ 控制。在 $L^2$ 上还有更紧的 $\sup_\theta|\widehat w(\theta)|$。这是因为在双边平稳路径空间，时间平移是强连续酉群，$T$ 是它的卷积在时零可测空间上的正交压缩。也可对 $[-R,R]$ 上的路径乘子用 Plancherel，丢掉两端各 3 的边界后以平稳性除以区间长度再令 R 趋于无穷。若用 $\bar P$，则只需 $\sup|\operatorname{Re}\widehat w|$。Riesz–Thorin 插值给
$$
 \|T\|_{p\to p}\le L_1^{1-\theta}L_2^\theta,\qquad
 \theta=2\min(1/p,1-1/p) .
$$
$L_1,L_2$ 为上述两个算子上端。程序取 $\theta=0,1/2,1$ 间的分段弦线上包。

设 $\xi$ 是频率，$w_0=\sin^2(\xi/2)$。一般乘子的模平方为
$$
 \frac{(e^x-1)^2+4e^x w_0}{x^2+\xi^2}
 [(a+b+c)^2-4(ab+bc+4ac)w_0+16acw_0^2].
$$
在 $w_0$ 固定时取最小 $|\xi|=2\arcsin\sqrt{w_0}$。前因子在 $0\le\xi\le\pi$ 单调不增，由其积分表示
$\int_0^1\int_0^1 e^{x(t+s)}\cos(\xi(t-s))\,dt\,ds$ 立即可见。$w_0$ 作 128 等分。在左端取前因子时，以
$2\sum_{n=1}^{24}(4w_0)^n/[n^2\binom{2n}n]$ 作 $\xi^2$ 下端，此正项级数由 $\arcsin^2$ 的 Taylor 展开给出。二次因子按端点与弦偏差上包。

偶乘子把 $e^{xt}$ 在单格中替换为 $e^{x/2}$，差的绝对积分为 $(e^{x/2}-1)^2/x$，逐格另付。剩余的实变换除 $e^{x/2}$ 后恰为
$$
 \frac{\sin(\xi/2)}{\xi/2}\cos(\xi/2)
 [a+b(1-4w_0)+c(1-12w_0+16w_0^2)] .
$$
用相同分格、左端 sinc 和 $\sqrt{1-w_0}$ 上包，最后与一般乘子的上端取小。

$C_{VD}$ 将 C 以中间非零元 $C_{11}$ 为主元，写成
$uu^\top/C_{11}+e_0m^\top+n e_0^\top$。$u=(r,-C_{11},0)$，$r$ 取 $.9 C_{00}C_{11}$ 的平方根上包。其余槽按等式求 m,n，程序逐元验证。于是每个秩一项是两个时移卷积的乘积带同刻 g，相应的 $L^p$ 乘子可分开支付。$C_{DD}$ 则对固定早格取该行在晚时的偶乘子，与早格的 $\int t e^{x(t-m)}dt$ 相乘。不同的绝对上端取小只针对同一真实边缘量。

## 4　真实边缘矩与数值保护

沿用 [a_global](../a_global/PROOF.md) 的物理归一化。对每个实平均的乘积用复模长的上包。所有 Hölder 指数的倒数都是 $1/168$ 的倍数，加入乘积时倒数相加，未用份额由常数 1 充填。每一组先给出真正边缘量的上界，再取其最小值。仅当因子位于同一时刻时使用同刻乘积界。

* $\|X_i\|_p$ 在 $p=2,6,8,12,14$ 来自 [free_mean 的 moments](../free_mean/prices.json)，四次用 [fourth](../free_mean/direct.json)。不同模的同时乘积在 $p=2,3,4$ 用 [b_floor](../b_floor/checked.json) 的 pairs 第 $2p$ 行。该证书的无向元组轨道数为 12，在这里也由 [a_global 的 orbit 检查](../a_global/bound.py) 逐对核验。
* $\|D_i\|_2$ 用 [free_mean 的 force_rms](../free_mean/prices.json)，三、四次用 [strong_score](../strong_score/force.json) 各第 0 项，四次另用 [paired_caps](../paired_caps/moments.json)。[moments.py](moments.py) 在 [相同支持线](../free_mean/inputs.py) 下复用 [联合力矩证书](../joint_forces/PROOF.md)，取 $U^0=1$，得到相同物理时刻的 $\mu|D_i X_j|^3$（键 3ij0）和 $\mu|D_j X_k X_l|^2$（键 2ij0，从 acdd 移走 i,j）。共七加五个输入，浮点搜索只产生 [切线提议](anchors.json)，数值由有理复算 [moments.json](moments.json) 决定。
* 在 $V_i$ 中将真实速度写成二次流加梯度残差，分别求价后相加。二次流的单方向二范由 [可见流各壳](../vis_flow/visible.json) 除壳维数再开方，四、六范沿用 [a_global](../a_global/checked.json) 的 velocity_U。残差二范用 [local_residual](../local_residual/paired.json) 除壳维数的平方根。
* 在 $C_1,C_{DD}$ 用同起点的两条条件独立正向流，第一支的切向量为 $Y=J_{t-r}v(X_0)$，作用在该支末端的 $H,D_i$ 上。第二支读 $P_rD_i$ 或 $P_r(g\bar P_sD_j)$。由 [真实强收缩](../burn_stein/PROOF.md)，$\|Y\|\le\|v(X_0)\|$。二、四、六阶分别用全场矩 $1.171432,1045.700,2320003$。群等变给各壳单复坐标的 p 阶上端再除 $n_i2^{p/2-1}$，其中 $n_i=6,12,24$。在 $D_i$ 的一阶导数中，单腿 $D_a,D_d$ 的导数行六范用原 [row](../a_global/checked.json)，其余场腿求导给相应 $Y_i$。没有对反向得分求导。

[curve.py](curve.py) 的指数、分数、根和加总均用有理上包。指数 $0\le u<2$ 取至 35 阶，加 $2u^{36}/36!$ 后向上取到 $10^{-24}$，负指数用倒数向下取到同一格。每次误差小于 $\epsilon=10^{-22}$。C 单元误差不超过 $11\epsilon$，因为 $\sum|W_{uv}|/(uv)<11$。双时间积分中指数乘积小于 2，$t\le3$，面积 9，补 $10^4\epsilon$ 乘未滤波的单个乘积范，足以覆盖该舍入。在第 2 节的累计中 $x,y>.04$，$.05<-z<1$，涉及的指数绝对值小于 2。故 $b_m$ 单元绝对误差至多 $10^3\epsilon$，每个固定格积分绝对误差至多 $100\epsilon$（尚未乘 $b_m$），且 $|b_m|<12$。计算两端分别外加共 $10^5\epsilon$ 的累计裕量。原绝对核价由 [a_global](../a_global/checked.json) 给出。无新的物理时间离散或传播截断。

## 5　哪一项限制判号

[合计表](checked.json) 的取价顺序如下。中列为同一重排及同一真实矩，去掉有符号累计与频率估计后的上包。右列给使用这些方法后的上包。各分项上舍入显示。

| 项 | 逐格绝对值 | 保留时间换号 |
|---|---:|---:|
| $C_0$ 的非线性 | .131329 | .038860 |
| $C_1$ | .241657 | .241657 |
| $C_{VD}$ | 1.569761 | 1.070117 |
| $C_{DD}$ | 1.173652 | .927452 |
| 原点非线性 | .118952 | .118952 |
| 纯对角的变化 | .007300 | .007300 |

由未显示舍入值，$|K(0,0)-F|\le2.404334485841865754$、$|F|\le2.413127949824477335$。原 [全五帧](../a_global/PROOF.md) 两个上端分别为 5.995224、6.004017。本表并未与六零模子项的估计相加。即使将其余各项设为零，单独的 $C_{VD}$ 取价也无法接近 $10^{-5}$。

这一点有可检验的结构原因。只针对 $C_{VD}$，考虑保留时间平移的平稳性、各标量输入的范上端及同刻乘积上端，而不使用生成元联系的松弛。给一个均匀圆周相位 $\theta$，每格平移 $\pi$，在该松弛内令
$$
 v_a=.1e^{i\theta},\qquad D_d=.4e^{i\theta},\qquad
 X_d=.1e^{i\theta},\qquad X_c=.1e^{-3i\theta}.
$$
取 $v_a$ 全由二次流标记承载，其余未列的单腿输入为零。保留配对次序与重复槽。这里标记只受价格约束，特别没有要求其为给定 X 的真实二次多项式。真实动力学不能由此例替代。已对 $C_{VD}$ 中所用的所有标量范和联合范核对上端。

置
$$
 Z(x,y;i,j)=\operatorname{Re}\sum_{u,w}
 \frac{W_{uw}}{uw}
 \frac{((-1)^{iu}-e^{-xu})((-1)^{jw}-e^{-yw})}
 {(x-\mathrm i\pi i)(y+\mathrm i\pi j)} .
$$
此处 i,j 为整数谐波编号，$\mathrm i$ 是虚数单位。取 $x=.004q_a,y=.004q_d$。保留全部六行时仅三行不为零，其有符号和是
$$
 \frac1{2500}\left[Z(x,y;1,1)+\tfrac13 Z(x+y,y;2,1)+\tfrac23 Z(x,2y;1,2)\right]
 >.001025 .
$$
[test.py](test.py) 用 Machin 公式和交错级数作有理下包。主项增益大于 2.613，说明原三、四阶响应消去是低频性质。控制全部频率的换号卷积时，必须用真实动力学对时间谱或各力之间的关系作额外限制，或让这一项与其他项直接消去。此例只否定上述对 $C_{VD}$ 单独取价的分辨率，既不是原模型的反例，也没有证明真实 $C_{VD}$ 非零。

## 6　复算与适用范围

在仓库根执行

~~~powershell
python -B -X utf8 goal03_dynamic/finite_curl/verify.py --full
~~~

去掉 --full 时复用 12 个同刻矩。快速路径逐字段检查 [有限链与频率测试](test.json) 及主表。完整路径再用有理核核验 [提议参数](anchors.json)，不运行浮点选点。原静态证书及速度、场与力的上游条件照旧，没有新抽样或确认集访问。结果仅在连续稳态上成立，原初态与离散步长的转换尚需独立控制。没有获得 A 的 KL 正下界，也没有给三维临界标度作确认。
