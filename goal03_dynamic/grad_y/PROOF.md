# 均匀模的真实短时跨模导数

本估计只作用在原三维连续主动稳态，也适用于需要先对非零腿求导的历史项。没有使用 OU 时间替代。采用[原反向恒等式](../six/PROOF.md)的单位，$s=x-t$ 是物理时长，不除以帧距。标记字母 a、d、c 分别指 $K_j=9,18,45$ 的一个复 Fourier 模；实场的正负腿各计一次。取 $Y=X_0-.824,\ R=\|X\|^2,\ A=\|\nabla_{\rm space}X\|^2$，$U=Y^2+.115\|X_\perp\|^2$。

## 1　从零模离开的路径价格

沿真实过程中 $[t,x]$ 的轨道，置 $v(u)=J_{x-u,x}^*e_0$，其中 J 为流的初值导数。由[真实切向估计](../current/PROOF.md)中的局部化与矩上端，可以在均值内求导。取 Fourier 分量，使
$$
 \partial_{-j} P_sY^6(X_t)=6 E[Y(X_x)^5 v_j(s)\mid X_t].
$$
在以下绝对值估计中交换 $j$ 与 $-j$ 无影响。反向参数 u 下 $v'=(DB(X_{x-u}))^*v$，$v(0)=e_0$。令 $\Gamma=-1+.00781 A(X_{x-u})$，$q(u)=e^{-\int_0^u\Gamma}v(u)$。对任一实向量 z，保留三次力的非正项，[同一切向配方](../current/PROOF.md)给
$$
 \langle z,(DB)^* z\rangle\le\Gamma\|z\|^2-\tfrac12\|Xz\|^2,
 \qquad .00781\ge .02^2(35512/455)/4.
$$
$Xz$ 为未截断空间乘积。因此 $\|q\|\le1$。从零模进入非零子空间的源恰为
$$
 F=\Pi_\perp (DB)^*e_0
 =\Pi_\perp[-X^2/2+.04K X].
$$
这里 $\Pi_\perp$ 投到球内非零模，第二项来自对主动漂移求导再空间分部，符号为正。于是
$$
 (\|q_\perp\|^2)'\le -\|X q_\perp\|^2+2\|F\|\|q_\perp\|,
 \qquad
 \|q_\perp(u)\|\le I(u):=\int_0^u\|F(X_{x-a})\|\,da.
$$
最后一步可先在范数内加正则化。积分第一式还得 $\int_0^s\|X q_\perp\|^2\le I(s)^2$。单模方程的裸对角 $-1-K_j-\Gamma\le0$，三次项按 $\|X e_j\|=\sqrt R$ 估，主动交叉项按 $\|\nabla X\cdot\nabla e_j\|\le\sqrt{K_j A}$ 估，故
$$
 |q_j(s)|\le\int_0^s|F_j|\,du+
 \tfrac12\sqrt{\int_0^s R\,du}\ I(s)
 +.04\sqrt{K_j}\int_0^s\sqrt A\,I(u)\,du. \tag{1}
$$
三个积分都用 $X_{x-u}$。另一条界利用壳大小 $n_j=6,12,24$。对立方群不变的非负路径权 H，正负复腿等长给
$$
 E H |q_j|^6\le (4 n_j)^{-1} E H I(s)^6 . \tag{2}
$$
确实每个相关壳为单一轨道，壳内六次方之和至多为共轭对实长度六次方和的 $1/4$。真稳态和真流同变，无需逐条轨迹对称。

## 2　六阶静态源及高阶补偿

[程序](field.py)中 G 为均值零、方差 $1/(K_i+2.974)$ 的实 Fourier 高斯，$Z=.824 e_0+G$，$X=Z+W$ 使用[同一 Stein 耦合](../stein/PROOF.md)。记 $G=G_0 e_0+g,\ W=d e_0+u,\ w=\|u\|,\ T=\langle u,Ku\rangle,\ a_j=.04K_j-.824$。那么
$$
 F(X)= F(Z)+a u-G_0u-dg-du-\Pi_\perp(gu)-\tfrac12\Pi_\perp u^2,
 \quad F_j(Z)=a_jG_j-\tfrac12\sum_{r+l=j}G_rG_l .
$$
[静态回执](field.json)的 terms 按此七项给出各自 $L^p$ 范上包，键 0 表示整个非零球的实长度，其他键为单模。程序分别将总数和分项向上取整。

* 在白化复 Fourier 坐标中，$F_j(Z)$ 的线性及有序二次系数 L、$Q_{rl}$ 向零舍入到 $10^{-12}$，原二次项因 $j\ne0$ 无自缩并。计算模长平方的 Wick 分解。常数为 $L^2+2\sum Q_{rl}^2$，线性核为 $4LQ_{j0}$（零模），二次核来自 $L^2$ 及每对 $4 Q_{rl}^2$，剩余腿为 $j,-j$ 及 $r,-r$。三四次核直接由两侧乘积给出。向量情形先对输出 j 求和。相同无序多重集的系数先合并，再以 $\prod_i m_i!/d!$ 计入 d 阶有序核平方。由[Wick 收缩图界](../stein/PROOF.md)用一维 Hermite 乘积的 $p/2$ 次幂付费。舍入余项每阶核 HS 范至多为有序槽数开方乘 $10^{-12}$，按向量 Hermite 的 p 次幂另付。
* 使用[整体](../stein_diss/block.json)、[扩阶](../stein_leg/terms.json)和[非零模](../stein_perp/PROOF.md)回执。记 $B_p\ge E w^{p-2}T$，可由 $E\|W\|^{p-2}T$ 代入。由 $T\le81w^2$ 有 $\|\sqrt T\|_p\le(81^{p/2-1}B_p)^{1/p}$。按共轭对和立方群，$\|u_j\|_p^p\le 2 B_p/(2^{p/2}n_j K_j)$，也可取[同一耦合单对价格](../stein_leg/PROOF.md)。整体 $a u$ 按 $\max|a_j|/\sqrt{K_j}$ 乘 $\sqrt T$。
* $G_0$、单模 $g_j$ 分别取实、圆复高斯偶阶矩。$\|g\|^2$ 的第 r 个累积量为 $2^{r-1}(r-1)!\sum_{i\ne0}(K_i+2.974)^{-r}$。$\Pi_\perp(gu)$ 单模至多 $\|g\|w$，整体取乘法矩阵 $g_{k-l}$ 的算子范乘 w。其厄米扩张为 244 维线性高斯矩阵，两个方差块对角，最大值至多 $\sum_{i\ne0}1/(K_i+2.974)$。由[迹矩递推](../stein_square_review/REVIEW.md)其偶阶 p 矩至多 $244(p-1)!!$ 乘此方差的 $p/2$ 次方。最后 $u^2$ 的单模至多 $w^2$，整体至多 $\sqrt{122} w^2$。高斯与位移的乘积只用 Hölder。

## 3　时距与加权价格

对 $n=0,1,2$，[时距回执](transfer.json)的 J_slope 按升序 n 给出
$$
 \left(E|Y(X_x)|^{2n}|v_j(s)|^6\right)^{1/6}
 \le s C_{j,n}(H),\qquad 0\le s\le H\le.016.
$$
以下 H 表示表中时距上端。零时由初值直接成立。令 $\bar A$ 为时段平均。在 $\bar A\le M$ 上按 $\exp((.00781M-1)H)$ 付费。式 (2) 给 $(4n_j)^{-1/6}$ 乘 $\|F\|_p\|Y\|_h^{n/3}$，式 (1) 给三项相加，均已除以 s。首项将 F 换成 $F_j$，不含角向因子。其余两项分别用
$$
 \tfrac12\sqrt H\|\sqrt R\|_a\|F\|_p\|Y\|_h^{n/3},
 \quad .02\sqrt{K_j}H\|\sqrt A\|_a\|F\|_p\|Y\|_h^{n/3}.
$$
由时间 Minkowski 和 Hölder，逐项只需 $1/p+1/a+n/(3h)\le1/6$，无额外因子时删去相应项。最后一项的 $1/2$ 来自时间三角形。根号 R 用 $Z+W$，根号 A 的高斯部分按 $\sqrt{81/83.974}$ 乘 122 维实标准高斯半径，位移部分按 $\sqrt T$。Y 用零模高斯加整体位移，或 $\mu U^{h/2}$。

在 $\bar A>M$ 上，利用[原物理指数界](../../research154/cert.py) $\mu e^{.3 A}\le e^{95.324}$ 和时间 Jensen，以式 (2) 及 Hölder 指数 $14,14,42$ 支付
$$
 (4 n_j)^{-1/6}\|F\|_{14}\|Y\|_{14n}^{n/3}
 \exp([95.324-(.3-14\cdot .00781H)M]/14).
$$
$n=0$ 时 Y 因子取 1。程序对 M 取有限个备选上包的最小值。指数非负时自变量小于 1，100 项 Taylor 后用两倍首漏项，负指数用正项部分和的倒数。所有输入小数按有理数处理，开根后整数幂核验。

## 4　与历史项拼接

令 $y\le r_k,r_l\le t\le x$，$x-y\le H$。按[真实半群多项式界](../lag_cv/PROOF.md)记
$$
 Q_a(H,V)=\sum_{r=0}^a {a\choose r}H^{a-r} V_r\prod_{m=r}^{a-1}(30.41+4m).
$$
沿用[物理漂移及观测腿价格](../orbit_new/REPORT.md)，$D_r=\mu |D_i^-|^2 U^r,\ L_{k,r}=\mu |X_k|^6 U^r$。若 $3a+b+c+n=15$，将 $|Y(X_x)|^5$ 分成 $a,b/3,c/3,n/3$ 四份，按 $2,6,6,6$ 用 Hölder。先用 Markov 性把导数写成整条历史上的条件期望，再逐条用 $Y^2\le U$，得
$$
 \left|E[D_i^-(X_y) X_k(X_{r_k})X_l(X_{r_l})
             (\partial_{-j}P_sY^6)(X_t)]\right|
 \le 6s\,C_{j,n}(H) Q_a(H,D)^{1/2}
     Q_b(H,L_k)^{1/6} Q_c(H,L_l)^{1/6}.
$$
各 Q 可单独换成对应的实际时距上端。history_slope 的键依次为早端 i、求导 j，其他两腿按波数平方递增。slope **已含 6，仍须乘 s**。遍历 $a\le3,\ b,c\le4,\ n\le2$。没有把末端 $Y^{2b}$ 的矩直接当成早端 $U^b$ 的矩。

本计算未新增任何样本或轨迹，沿用上游各条件事件。它只给连续稳态中这一类导数的绝对价格。时距按完整区间上包，无新时间步近似。没有消除原初态与离散步偏差，没有结清其余传播余项或得出符号。

复算时在仓库根目录依次执行，标准输出与同名 JSON 比较。
~~~text
python -B -X utf8 goal03_dynamic/grad_y/field.py
python -B -X utf8 goal03_dynamic/grad_y/transfer.py
~~~
