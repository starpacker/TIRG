# 对真实稳态的第一次插入作完整静态展开

[有限恒等式](PROOF.md)中 $\mu[S+\mathcal Q(A)]$ 的曝光差可以不作 Gaussian 闭合。下面对全部 123 模构造静态多项式及有理的双侧界。两项完整动态余项仍在恒等式右端，不能从静态项判断物理符号。

## 两种分解

所有系数取有限帧距减原点。第一种按 $\mathrm dU$，即 [PROOF.md](PROOF.md) 式 (1)，输出中的 canonical 与 total。第二种直接用[二次试探](../energy/PROOF.md)中的 H。该文采用反向的损失定义，所以在本文件记 $\tilde H=-H$。通常 $\tilde H\ne\mathrm dU$，后者还含 $\mathrm dc\wedge \mathrm dd$。由 $\alpha^{[0]}=\delta_{B^0}\tilde H+\mathrm dG'$ 以及 $\delta_{B^0}=\delta_B+\iota_D$，可把 (1) 中的 S、A 换成
$$
 S'=\mathcal D^{(0)}R_0^{(0)}\langle \mathrm dB,\tilde H\rangle,\qquad
 A'=\alpha^{[1]}+\iota_D\tilde H .
$$
此时 $\mu S'=\mu\langle\mathrm dB,\tilde H\rangle$，可直接沿用试探证明里的三腿估价。程序另按 $S'$ 的完整静态式作独立报价。trial_QA 对应 $\mathcal Q(A')$，trial_total 对应 $S'+\mathcal Q(A')$。基准下两种总定价必须相同，分项可不同。propagation 对应 $\mathcal Q(\alpha^{[1]})$。

## 五次及以下的 Wick 核

记 $y=X-.824e_0$。作用在未替换的非零输出 i 上时，比较力 D 为
$$
 D_i=e_1 y_i +\sum_{p+l=i} b_{pl}:y_p y_l:
 -\frac16\sum_{p+l+m=i}:y_p y_l y_m:,
$$
$$
 e_1=2.974-1-\frac{.824^2+\sum_j 1/Q_j}{2},\qquad
 b_{pl}=-.02\cdot9p\cdot l-.824/2 .
$$
求和为有序腿且每条腿在球内。此处替换前的输出只有原外腿和两外腿之和，后者只在球内使用，二者均非零。替换后的零模或相反对一律保留。Wick 乘积在两个块间作所有部分匹配，每对相反腿给 $1/Q_i$。每个同次单项以其全部速率和作 OU 特征值。

程序对早侧、外层、晚侧分别以这种代数实现 [finite.py](finite.py) 中的每次时间卷积。给 $M\,\mathrm dE$，$\mathcal Q$ 先分别在两个 Wick 块中选取 i 与 j，移除后在余下两块间作部分匹配。若未配对的场腿为 T，则按
$$
 \frac{2g(k_i-k_j)}{Q_i+Q_j+Q(T)}
$$
乘上 $y_{i+j}:y^T:$，最后一次乘法仍做 Wick 收缩。该顺序先对原始二形式用逆，再乘旋度。静态 S 用三腿标量逆后再作 D 插入。回溯项用 $\mathcal D^{(1)}(M\,\mathrm dE)=(\mathcal D^{(0)}M)\,\mathrm dE+M\,\mathrm d(\mathcal D^{(0)}E)$。试探项直接用 $\iota_D(\mathrm dy_i\wedge\mathrm dy_j)=D_i\mathrm dy_j-D_j\mathrm dy_i$ 重算。所有时间因子先以有理数包住有限值减原点，再向外取整到 $10^{-24}$，乘静态核的有理系数后再次向外取整，同一单项的有符号系数做整数加法。两种分解总常数项均通过 [finite.py](finite.py) 的专用连通树独立校验。

[压缩系数表](coefficients.json.gz)每行含按 modes 编号的有序化单项、其有符号轴置换下的轨道大小 o，以及 columns 所列每项的下上端整数。系数单位 $10^{-24}$，给的是整个轨道的系数和。取轨道平均后每个成员的系数还应除 o。轴反演把单项变为复共轭，平均即实值。该操作仅用于真实总体期望。

## 位移 Taylor 界

令 P 是上述任一组装后的静态多项式，写 $T_j(Z)=\nabla^j P(Z)/j!$。取 $\mu,\gamma$ 的六阶最优耦合，$W=X-Z$，坐标同样平移，不影响差。由 [原六阶证书](../review/REVIEW.md) 条件下的 $\|\|W\|\|_6\le.4762$，
$$
 |(\mu-\gamma)P|\le\sum_{j=1}^5 .4762^j\,
 \|\|T_j(Z)\|_{\rm HS}\|_{6/(6-j)} .
$$
$j\le3$ 用二范。$j=4$ 为仿射高斯张量，四矩展开给四范至多 $3^{1/4}$ 倍二范，程序用 1.317。$j=5$ 是常数。独立 Wick 阶与有序化多重指标在二范下正交。设某单项系数和为 C，轨道大小 o，模 i 的重数为 $n_i$。它对 $E\|T_j\|_{\rm HS}^2$ 的贡献恰为
$$
 \frac{C^2\prod_i n_i!}{o\,j!\prod_i Q_i^{n_i}}
 [t^j]\prod_i (1+Q_i t)^{n_i}.
$$
因为选 j 条有标签腿求导后，余下腿的 Wick 平方范数是各重数阶乘乘精度倒数，导数的有序重数给 $1/j!$ 和上述选法。复 Fourier 表示与实正交基酉等价，平方用 Hermitian 范数。整数汇总时所有平方和贡献均向上取整到 $10^{-60}$。

[静态报价](static_price.json)给原分解总价约 $5.464\cdot10^{-4}$，试探分解的 $\mathcal Q(A')$ 约 $5.545\cdot10^{-4}$。这些费用已显著大于待分辨值，不能把比较律上的正号外推。下文的动量块估价收紧了这一步。

## 同一耦合的非零壳权

按[同一耦合](../zero_static/PROOF.md)和 [T228](../t228/PROOF.md)，可同时使用 $E\sum J_i|W_i|^2\le B$ 和六矩。令 $J_0=0$，$\bar J_i=J_i+.02$，$\bar B=B+.02(.4762)^2$。给导数的 j 个有标签动量 I，记 $g(I)=\sum_{i\in I}\bar J_i/j$。在上面的二范求和中，按每次选腿 I 额外乘 $g(I)^{-a}$，得到加权导数 $T_j/g^{a/2}$ 的平方二范。对 $0\le a\le1$，由凹性
$$
 \sum_I g(I)^a |W^I|^2\le
 \left(\sum_i\bar J_i|W_i|^2\right)^a\|W\|^{2(j-a)} .
$$
对每个 Gaussian 剩余 Wick 阶 $m$，Hölder 后只须再付 $\bar B^{a/2}(.4762)^{j-a}$ 乘加权导数 r 范，$a/2+(j-a)/6+1/r\le1$。当 $m=0$ 时无需给 r 留指数。纯 m 阶 Wick 张量的 r 范与二范之比，对于偶 r 至多等于标准一维 $He_m$ 的同一比值。将 Wick 平方和的 r 阶矩按配对展开，单个配对网络每个指标恰出现两次，依次对指标作 Cauchy 得各张量 HS 范数的乘积。配对数由一维 Hermite 乘法精确计，二范归一化除 $(m!)^{r/2}$。$r=3$ 用二、四范对数凸插值。

$m=0$ 时另按导数动量分两组 T、R。总动量为零，使矩阵按 T 的组动量 p 分块。故算子范数至多为最大块 HS 范数。程序只按 T 的平均权作上述 Jensen，$j=2$ 则两条腿各付单独权，代价 $\bar B$。由于已作轴群平均，同一 p 轨道上各块平方和相等。每条有标签划分的贡献应除以划分方案数与 p 的轨道大小。

$j=4,m=1$ 时按两腿对两腿写成中心实对称高斯矩阵 A，分母为 $[g(T)g(R)]^{1/16}$，故总 $a=1/4$。写 $A=\sum Z_i^0 A_i$，其中 $Z_i^0$ 独立标准实高斯。Wick 配对及 $\operatorname{tr}(A_iA_j A_i A_j)\le\operatorname{tr}(A_i^2A_j^2)$ 给
$$
 E\|A\|_{\rm op}^4\le E\operatorname{tr}(A^4)
 \le3\operatorname{tr}[(EA^2)^2]\le3\sum_p[\operatorname{tr}(EA^2)_{pp}]^2 .
$$
末步利用平移不变性给 $EA^2$ 在总动量上分块，每个半正定块的迹平方控制其平方迹。程序由对应的加权二范和计算这些迹。每个 (j,m) 用已证上界的较小者，最后三角相加。[加权报价](weighted.json)给试探分解的 $\mathcal Q(A')$ 静态迁移合计约 $1.215\cdot10^{-4}$，仍大于可分辨量。

## 复算

从仓库根分别运行以下命令，前两条均不修改文件。加第三条的选项会重新生成本目录的系数表。

~~~text
python -B -X utf8 goal03_dynamic/triangle2/static_price.py
python -B -X utf8 goal03_dynamic/triangle2/weighted.py
python -B -X utf8 goal03_dynamic/triangle2/static_price.py --coefficients
~~~
