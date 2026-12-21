# 真实反向漂移中余速的中心与半径

在原三维有限盒的连续主动稳态，至少五个普通中心零模的曝光内历史，动态余项的绝对上端从 $3.369162$ 降至 $2.401370$。单位是 $10^{-6}$ 的 $E[O_\Sigma]/h^2$。这是对[原共同时间核](../density_peak/checked.json)的替换定价，保留各读数顺序、标记、符号和终端协方差，不涉及准备段。没有给出其余历史的符号、离散误差或相机 KL 下端。

本次计价用同一真实律 $\mu=r\gamma$，其中 $\gamma=N(.824e_0,Q^{-1})$，$q_i=2.974+9|i|^2$。取[频带 144](../density_high/REPORT.md)给出的 $\sigma=\|r-1\|_{2,\gamma}\le1.046967238675849$，保留其全部输入条件。没有引入新的经验矩、采样事件或轨迹。

## 1　将未知余速的一半改写为显式四次多项式

记 $D=B+Q(X-.824e_0)$，$v=B-\nabla\log\mu$，$U=\delta_\gamma H$，$T=v-U$，$g=\iota_{D-U}H$。使用[原二形式与核](../hodge_force/PROOF.md)和[平稳分部](../local_residual/PROOF.md)。$dT=0$，$\delta_\mu H=U-g+\iota_T H$，故
$$
 0=\mu T\cdot\delta_\mu H=\mu T\cdot(U-g),\qquad
 \mu T\cdot U=-\mu|T|^2 .
$$
后一式利用 $T$ 是梯度而 $\operatorname{div}(\mu v)=0$。因此
$$
 \|T+g/2\|_{2,\mu}=\tfrac12\|g\|_{2,\mu},
 \qquad \|T\|_{2,\mu}\le\|g\|_{2,\mu}.
$$
向量范按全场 123 个实坐标计算，等于含正负波矢的复表示范。令 $G=\sum_i|g_i|^2$，只需
$$
 \mu G\le\gamma G+\sigma\sqrt{\operatorname{Var}_\gamma G}.
$$
式右侧可以由有限次 Wick 配对给上界。高于二阶的 $T$ 矩无需假设。

## 2　四顶点配对保留共同输出

记 $A_{n,k}(I)$ 为 $g_k$ 的白化对称有序核，即原核除以 $\sqrt{\prod_{t\in I}q_t}$，$\sum I=k$，$0\le n\le4$。实场共轭对应所有指标取负。展开 $\gamma G^2$，顶点为 $0,1,2,3$，输出按 $(0,1),(2,3)$ 分别取相反动量。各点内为 Wick 积，所以输入腿只在异点间配对。边数 $m_{ij}$ 给出顶点次数 $d_i=\sum_{j\ne i}m_{ij}$，带标签重数是 $\prod_i d_i!/\prod_{i<j}m_{ij}!$。删去两组间没有边的图，恰扣除 $(\gamma G)^2$。

任取四顶点的一种完美匹配，先收缩每对 $(i,j)$ 内的 $\ell=m_{ij}$ 条边。若它也是原输出对，则一并收缩输出。对 $d$ 阶顶点，把 $|A_{d,k}(I)|^2$ 按如下动量 $p$ 分箱求和为 $B_{a,d,d-\ell}(p)$。

* 原输出对选 $a=0$，$p$ 是剩下 $d-\ell$ 个输入的总动量。
* 另一种输出关系选 $a=2$，$p$ 是剩下的输入总动量减去所在顶点的输出 $k$。

箱号既由未收缩指标决定，也由共享指标决定，两点对应箱号互为相反数。故在每个箱内对共享指标作 Cauchy，随后对未收缩指标求平方和，所得收缩核的 HS 范平方不超过
$$
 C_{ij}=\sum_p B_{a,d_i,d_i-\ell}(p)\, B_{a,d_j,d_j-\ell}(-p).
$$
另两点作同样处理，最后仅剩两个张量按外腿置换与符号翻转的内积。每张图的绝对值上端可取三种匹配的 $\sqrt{C_{ij}C_{kl}}$ 的最小值。整个推导适用于空输入和零条共享边。

[size.py](size.py) 复用[原分箱](../local_residual/bins.json)中零位移输入的两种动量标签。全场核立方群等变，真箱质量在同一有符号轴置换轨道上相等。故两张轨道总量表相乘再除轨道大小给上界，即使上舍入后的各格不再彼此相等也成立。原分箱继承[逐项上舍入与整数累加证明](../local_residual/PROOF.md)。共有 616 张图，按组间边数 1 至 8 分别为 64、116、136、139、88、52、16、5 张。[结果](inputs.json)为
$$
 \gamma G\le .00270054147058182931,\qquad
 \operatorname{Var}_\gamma G\le .000067631128258093163767,\qquad
 \|g\|_{2,\mu}\le\tau=.106351333046894894316160.
$$

## 3　固定输出的高斯矩

还需对显式中心 $g_i/2$ 单独计价。对非零代表 $k=(0,0,1),(0,1,2),(0,1,1)$，输出没有常数。记
$$
 B_{n,\ell}(u)=\sum_{I:\,\sum_{j\le\ell}I_j=u}|A_{n,k}(I)|^2.
$$
[sweep.py](sweep.py) 按末腿由动量确定的非降序组枚举，乘 $n!/\prod m_j!$，再对 $\binom n\ell$ 个槽子集平均。重复的波矢仍按槽位置计数。质量以 $10^{-32}$ 为格上舍入，检查互补箱 $u\leftrightarrow k-u$ 与原二范按阶能量，误差小于 $10^{-19}$。

求偶数 $p$ 阶矩时，把 $p/2$ 个 $k$ 顶点排在 $p/2$ 个 $-k$ 顶点之前。已处理 $a$ 点后，令 $s_a(b)$ 上包所有带 $b$ 条未配对腿的部分收缩张量 HS 范之和，$s_0(0)=1$。加入 $n$ 阶顶点，取 $\ell$ 条输入连向旧腿，剩下 $b-\ell$ 条旧腿不变。将每个动量统一乘以新顶点输出的符号，旧腿总动量为 $jk$，其中 $j=a$ 当 $a<p/2$，否则 $j=a-p$。新顶点的 $\ell$ 条已配对腿总动量为 $u$ 时，未动旧腿之和为 $jk+u$，模长至多 $3(b-\ell)$。

将新核按 $\ell$ 条输入和 $n-\ell$ 条输出摊成矩阵。各 $u$ 对应的输入、输出子空间分别正交，所以算子范至多为可能箱中最大的 HS 范。未动的旧指标上取张量积恒等不改变该界。因而可逐项累加
$$
 s_{a+1}(b+n-2\ell)\ \mathrel{+}=\ s_a(b)
 \binom b\ell\binom n\ell\ell!\!
 \max_{|jk+u|\le3(b-\ell)}\sqrt{B_{n,\ell}(u)}.
$$
只舍去剩余顶点最多 $4(p-a-1)$ 腿仍无法闭合的项。$s_p(0)$ 上包 $\gamma|g_k|^p$。三代表的八范上界依次为 .097775、.037147、.056210。

## 4　末端多项式的共同复相位

[上游的真实半群证明](../density_propagate/PROOF.md)不变。在每个末端时间核的 33 个 Bernstein 控制点，先合并同一标记和早读的有符号终端多项式 $F=\sum_d F_d$。各阶 $F_d$ 在空间平移下带相同的非零动量，即标记与早读之和取负。原 $a,c,d,d$ 的任意非空真子集动量不为零。拆腿、去相反对、零模收缩均保持动量，[求轨道平均的子群](../density_five/wickbank.py)也固定标记与早读。因此复相位在圆上均匀，逐阶再乘任意复相位仍有此性质。

记 $V_d$ 为 [Gram 上包](../density_five/price.py)给出的 $\gamma|F_d|^2$ 上界。由 $\gamma(\Re F)^4=3\gamma|F|^4/8$ 和 $\gamma(\Re F_d)^2=\gamma|F_d|^2/2$ 得
$$
 \|F\|_{4,\gamma}\le {\cal H}(V)=
 \left[\tfrac83 E\left(\sum_d\sqrt{V_d/(2d!)}\,{\rm He}_d(W)\right)^4\right]^{1/4},
 \qquad W\sim N(0,1).
$$
证明取实正交白化坐标，各阶实核的 HS 范至多 $\sqrt{V_d/(2d!)}$。逐图依次收缩顶点，每步矩阵算子范由 HS 范控制，闭图绝对值至多为四个核范之积。带标签重数与单个实正态的概率论 Hermite 四次展开相同。计算用 Hermite 乘法公式，全部系数非负。

对 $p\ge4$ 用标准高斯 OU 的 $L^4\to L^p$ 超收缩，将 $\mathcal H$ 输入替换成 $((p-1)/3)^d V_d$。这里使用的是白化空间统一速率的辅助 OU，仅用于多项式矩。对 $2<p<4$，令 $\theta=2-4/p$。对有限和 $\sum_d 3^{d(\theta-z)/2} F_d$ 作复插值，$z=\theta$ 恢复原多项式，虚部只引入各阶相位。在带状域的两边分别用二范和四范，得到
$$
 \|F\|_{p,\gamma}\le
 \left(\sum_d3^{d\theta}V_d\right)^{(1-\theta)/2}
 {\cal H}\left((3^{d(\theta-1)}V_d)_d\right)^\theta .
$$
$p=2$ 直接取二范。各控制点得到上界后利用 Bernstein 非负基函数，其积分均为 $1/33$。逐段真实半群与早读使用原程序的 shifts，若目标范倒数为 $z$，早读有 $m$ 条且每条付指数 $l$，则终端取 $1/(z-m/l)$。中心 $g_i$ 取八范，故 $z=3/8,l=32$。其余三类使用原方案的指数，并允许逐历史取两种有效界的较小者。

## 5　真实标记与输出接口

以 $F_i$ 表示给定标记时刻初态的未来条件期望之和，含有符号时间积分。令 $A_i,B_i,V_i,G_i$ 依次上包 $\|F_i\|_{2,\gamma}$、$\|F_i\|_{4,\gamma}$、$\|U_i F_i\|_{2,\gamma}$ 和 $\|g_i F_i\|_{2,\gamma}$。后两项逐历史先作 Hölder，见 [reprice.py](reprice.py)。此处 $V_i$ 与第 4 节控制点的逐阶 Gram 量不同。四行按 $a,c,d$ 顺序存于 [checked.json](checked.json) 的 units。两个 d 槽的重数已在时间核内。

由 $D^-=\nabla\log r-v$，
$$
 \mu D_i^- F_i
 =\gamma(\nabla r)_i F_i-\mu U_iF_i-\mu(T_i+g_i/2)F_i+\mu g_i F_i/2.
$$
其中 $\mu|F_i|^2\le A_i^2+\sigma B_i^2$。立方群对称使三轨道内各模的余速球均方相同，轨道大小 $n_i=6,24,12$。联合 Cauchy 后的三笔上端为
$$
 \begin{aligned}
 C_{\rm ball}&=\tfrac{\tau}{2}\sqrt{\sum_i(A_i^2+\sigma B_i^2)/n_i},\\
 C_{\rm center}&=\tfrac12\sum_i(\|g_i\|_{2,\gamma}A_i+\sigma G_i),\\
 C_U&=\sum_i(\|U_i\|_{2,\gamma}A_i+\sigma V_i).
 \end{aligned}
$$
后两式均用 $r=1+(r-1)$。导数项继续取[原两条能量界](../density_multiply/checked.json)的较小值。动态总价由未舍入的各笔相加再向上舍入。

| 项 | 原上端 | 新上端 |
|---|---:|---:|
| 密度导数 | 1.296332 | 1.296332 |
| 余速球残差与显式中心 | 1.369060 | .342446 + .138442 |
| 二次流 | .703771 | .624151 |
| 动态合计 | 3.369162 | 2.401370 |

## 6　复算和小例核对

在仓库根执行下列命令。默认重算并比对已有 JSON。只有加 --write 且目标不存在时才新建回执。根式由整数幂比较或整数平方根向上取整，分箱后有理数计算。最终回执给出 24 位小数。

~~~powershell
python -B -X utf8 goal03_dynamic/density_multiplier_t/prepare.py
python -B -X utf8 goal03_dynamic/density_multiplier_t/reprice.py
python -B -X utf8 goal03_dynamic/density_multiplier_t/toy.py
~~~

[toy.py](toy.py) 对 $Z_0$ 实标准正态、$Z_1,Z_2$ 独立标准圆复正态、负标共轭的场，取
$$
 g_1=Z_1+Z_0 Z_1-(Z_0^2-1)Z_1+\tfrac13 Z_2 Z_{-1}(Z_0^2-1).
$$
直接展开普通单项式，按实正态双阶乘与圆复正态阶乘算二至十二阶偶矩，独立于分箱与 Wick 图计数。得到 $E|g_1|^2=38/9$、$E|g_1|^4=6068/27$、$\operatorname{Var}(2|g_1|^2)=67040/81$。逐项检查各界，并按 84 个历史回加四行及总价，见 [audit.json](audit.json)。此小例仅用于程序核对。
