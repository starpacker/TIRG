# 六个中心零模历史的真实半群证书

固定三维盒、原相机、连续主动稳态下，十次传播余项中六个中心零模的完整贡献满足
$$
 -1.917264818 \le 10^6 J_6 \le 1.916269798 .
$$
上端与下端均含反向漂移及其后所有真实传播。区间跨零。结果替换[原六零模费用](../signed_caps/REPORT.md)，不能与之再相加。此处没有给出五零模、其余历史、未选静态项或完整观测的符号。

沿用[六零模推导](../six/PROOF.md)的归一化 $h=.004$、动量 $a,c,d,d$ 和时间方向。实场复 Fourier 表示满足 $X_{-j}=\bar X_j$，$K_j=9|j|^2$，$q_j=K_j+2.974$。用 $Y=X_0-.824$，写 $\gamma=N(.824e_0,Q^{-1})$，$Q=\operatorname{diag}(q_i)$，$\mu=r\gamma$ 是真实不变律。定义 $D=B+Q(X-.824e_0)$，$L=L_0+D\cdot\nabla$，$L_0=\Delta-Q(X-.824e_0)\cdot\nabla$，$P_s=\exp(sL)$。物理时间 s 与格坐标 x 相差因子 h。所有复期望最终取实部。

## 1　通用的带动量半群上界

令 $\mathcal D(f)=\gamma|\nabla f|^2$，$V=\delta_\gamma D/2$，其中 $\delta_\gamma$ 为梯度在 $\gamma$ 下的伴随。用[全场证书](../density_gauge/PROOF.md)的试向量 A，取 $\eta=1.36522958/2$，$b=40.497$。该证明在施加稳态等式之前有点态不等式
$$
 \tfrac12\delta_\gamma(D-A)+\frac{\|A\|^2}{4\eta}
 \le (1-\eta)\,127.594439232931036 \le b .
$$
切片分部与格界两侧匹配同该文。对任意紧支光滑复函数，分部 $\gamma(\delta_\gamma A)|f|^2=2\operatorname{Re}\gamma(\bar f A\cdot\nabla f)$ 后 Young 给出
$$
 \gamma V |f|^2\le \eta\mathcal D(f)+b\gamma |f|^2.                  \tag{1}
$$
在有界球内 V 有界，故 (1) 也适用于球上零边界的 $H^1$ 函数。它没有要求测试函数为 r。

若空间平移 $\theta$ 下 f 乘相位 $\exp(i k\cdot\theta)$，称其动量为 k。对任意 $2\le p<\infty$ 有
$$
 \boxed{\ \|P_s f\|_{p,\gamma}
 \le e^{g(k,p)s}\|f\|_{p,\gamma},\qquad
 g(k,p)=\frac{2b}{p}-
 \left(\frac{4(p-1)}{p^2}-\frac{2\eta}{p}\right)
 (9\|k\|_1+2.974\|k\|_\infty).\ }                                  \tag{2}
$$

**无界漂移与复值测试。** 在实场空间半径 R 的欧氏球内先用退出即杀死的过程，初值取球内紧支光滑函数。球和全生成元均平移等变。球上漂移光滑有界，Dirichlet 问题的解 u 仍有同一动量。设 $w=|u|^{p/2-1}u$，则 $|w|^2=|u|^p$ 且 w 仍有动量 k。将方程乘 $|u|^{p-2}\bar u$ 并取实部，扩散加 OU 漂移扣除
$$
 \gamma\left[|u|^{p-2}\big(|\nabla u|^2+(p-2)|\nabla |u||^2\big)\right]
 \ \ge\ \frac{4(p-1)}{p^2}\mathcal D(w).
$$
模长方向的系数取等，正交方向用 $4(p-1)/p^2\le1$。在 $u=0$ 处，$p>2$ 的映射 $z\mapsto |z|^{p/2-1}z$ 及 $|z|^{p-2}z$ 一阶导数连续且为零，$p=2$ 直接用线性映射。故可按实二维链式法则处理。额外漂移的实部为 $\gamma D\cdot\nabla |u|^p/p=2\gamma V|w|^2/p$，边界无贡献。代 (1) 即
$$
 p^{-1}\partial_s\gamma|u|^p
 \le -[4(p-1)/p^2-2\eta/p]\mathcal D(w)+(2b/p)\gamma|u|^p .
$$
方括号正。把 w 零延拓，按复 Wick 展开，每个单项的 OU 能量权重是 $\sum q_j$，其动量为 $\sum j=k$。若共有 l 条腿，记 $A=\sum |j|^2-\|k\|_1\ge0$。逐腿用 $|n|\le1+(n^2-|n|)$ 得 $\|k\|_\infty\le l+A$，所以 $\sum q_j\ge9\|k\|_1+2.974\|k\|_\infty$。取 $\|k\|_\infty$ 条坐标值为 $0,\pm1$ 的腿可达此权。$k=0$ 时允许常数。积分即得 (2)。

退出球过程对非负初值的期望随 R 递增。原漂移有限维且由[径向耗散](../density_form/PROOF.md)不爆炸，故极限为真实期望。对有界紧支初值用支配收敛、Fatou 即得全空间 (2)。先在零动量上对 $|f|$ 用单调截断和球内光滑逼近，可知 $P_s|f|$ 在 $\gamma$ 下几乎处处有限。对任意动量的 $L^p$ 函数用截模长、截半径和保持动量的群平均逼近，或对球内 $L^p$ 初值直接延拓上述有界估计。用 $P_s|f|$ 控制极限得到相同结论。历史项均可从末端逐时用 (2)，无需求 $r\in L^\infty$，也未把 $\gamma$ 当作物理不变律。这一节可用于 J5 等其他扇区。若乘子为多动量和，须先分解或将动量下端改用零。

## 2　有符号传播与同刻消去

按[原反向分解](../six/PROOF.md)先得 $C\mu(Y^6 X_aX_cX_d^2)$ 和 84 个带一个最早标记 $D_i^- =D_i-2v_i$ 的真实历史，$v=B-\nabla\log\mu$。每个历史的初时 y、终时 x 及另三槽时间 $r_j\in[y,x]$ 均保留。对末端作
$$
 Y^6=\sum_{n=0,2,4,6} c_n :Y^n:,\qquad
 (c_n)=(15/m^3,45/m^2,15/m,1),\quad m=2.974 .
$$
给定 $t\in(y,x)$，记 $A_t=\{j:r_j\ge t\}$，$W_{A,n}=:Y^n:\prod_{j\in A}X_j$，$\nu_{A,n}=mn+\sum_{j\in A}q_j$。非零外腿无相反对，故这些乘积已 Wick 排序。于是
$$
 H_{A,n}=(L+\nu_{A,n})W_{A,n}=D\cdot\nabla W_{A,n}.
$$
从 x 至 y 分段使用一次精确 Duhamel 恒等式，比较衰减为
$$
 E_n(t)=\exp\{-h[mn(x-t)+\sum_j q_j(r_j-t)_+]\}.
$$
在 y 收到 $E_n(y)D_i^- W_{\mathrm{all}\setminus i,n}$，另有
$$
 h\int_y^x E_n(t)\,E_\mu\!\left[
 D_i^-(X_{hy})\!\!\prod_{j:r_j<t}X_j(hr_j)\ H_{A_t,n}(X_{ht})
 \right]dt .                                                       \tag{3}
$$
同刻乘子并入下一段，不求导。多项式可先用 Itô 公式局部化，径向耗散给任意有限时间区间的有限阶矩。未来真实多项式和初始标记乘积由 Hölder 与 $\mu|v|^2<\infty$ 可积，因此可去截断。式 (3) 内早段始终保留真实动力学。

[remerge.py](remerge.py)先将 (3) 的指数核乘回原 84 个反向时间核，再按新的相对时刻合并。无中间帧者以 $x-y=j+u,\ t-y=l+w$ 积去 u。若有中间帧，把原点移到 y 的整数部分，$y=v',x=j+u$。含正整数中间帧的第一时刻为 $\ell$。$t\ge\ell$ 时用 $t=l+w$，对 u 的积分下端在 $l=j$ 为 w，其余为 0。保留 $v'$ 的共同正归一权 $R e^{-Rv'}/(1-e^{-R})$，$R=h(q_i+\sum_{r_j=y}q_j)$。$t<\ell$ 时先改为 $t-y=l+w$，再按 $0\le v'\le\min(1,\ell-l-w)$ 积分，所有中间帧已并入 t。其指数差为零时用区间长度。相同动量标记、同一历史、同一格内保留四个 n 的系数向量。程序内频率放大 1000，指数公分母 250000。新核 $K_{i,n}$ 含 h，已按 $dt$ 的格单位计费。从滞后零核值除以 h 提取同刻系数 $S_{i,n}$。对每个 i,n 逐 Laurent 系数检查
$$
 S_{i,n}+\sum\int\nu_{A_t,n}\,K_{i,n}=\sum\int K^{\rm old}_i ,
$$
右端为原逆向标记核的有符号质量，不是其绝对值。

同刻高斯分部给 $\mu D_i^- F=2q_i\mu X_i F-\mu D_i F-2\mu\partial_{-i} F$。在此 $F=W_{\mathrm{all}\setminus i,n}$ 时导数为零。写 $W_n=W_{\mathrm{all},n}$、$\nu_n=\nu_{\mathrm{all},n}$。再用 $\mu L W_n=0$，静态项恰为 $\mu M$，其中
$$
 M=\sum_n c_n\left[
 \frac{C+\sum_i2q_i S_{i,n}}{\nu_n}D\cdot\nabla W_n
 -\sum_i S_{i,n}D_i W_{\mathrm{all}\setminus i,n}\right] .              \tag{4}
$$
i 只走 a,c,d 三类，两个 d 的重数已进 S。[static.py](static.py) 对 (4) 作完整立方群平均，先合并相同 Wick 轨道，后按重数定价。$10^6\gamma M$ 约为 $-.00049751036$，$10^6\|M-\gamma M\|_{2,\gamma}\le .106338139$，从而误差只付后者乘 $\sigma=\|r-1\|_{2,\gamma}$。

## 3　复相关的三笔共同费用

以 $F$ 表示 (3) 中在 y 条件化后的未来乘积，含末端有符号四通道核。设 $Z=\gamma r^2$，$\mathcal E=\mathcal D(r)$。用[真实速度分解](../hodge/PROOF.md) $v=U+T$ 和[同一真实律的余速球](../local_residual/PROOF.md) $\mu|T|^2\le\tau^2$。$D^-= \nabla\log r-v$，故
$$
 \mu(D_i^- F)=\gamma[(\nabla r)_i F]-\gamma[r U_i F]-\mu[T_i F] .
$$
复形式 $|E AB|\le\sqrt{E A\bar A}\sqrt{E B\bar B}$ 不要求 $AB$ 本身为 Hermitian 形式。每一项按下式定价，$s$ 可选 $6,8,\ldots,48$。
$$
\begin{array}{ll}
 \nabla r:&\|(\nabla r)_i\|_{2,\gamma}\,\|F\|_{2,\gamma},\\
 U:&\sqrt Z\,\|U_i\|_{s,\gamma}\,\|F\|_{2s/(s-2),\gamma},\\
 T:&Z^{1/4}\|T_i\|_{2,\mu}\,\|F\|_{4,\gamma}.
\end{array}                                                       \tag{5}
$$
末式用 $\mu|F|^2\le\sqrt Z\|F\|_{4,\gamma}^2$。向量实范是全有向 Fourier 模长平方和。每类壳的各向二矩相等，三壳不相交，维数 $d_a,d_c,d_d=6,24,12$。因此第一行对各壳的 F 费用先按标记求和为 $L_i$，再用 $\sqrt{\mathcal E}\sqrt{\sum L_i^2/d_i}$。第三行同理用 $\tau Z^{1/4}$。整个估计没有另取实部减半，也没有把一份总能量重复分配为三份。

**分段传播。** 将 (5) 要求的 F 范的倒数指数记为 $\alpha$。按时间从 y 至 t 走，遇到同一时刻的 b 条已读 X 腿，取该乘积的 $l/b$ 范，余下范的倒数指数相应减 $b/l$，$l=18,20,\ldots,84$。程序 [jerk.py](jerk.py) 对块内每种相同根重数 z 使用
$$
 \prod_j ((z_j l/2)!)^{1/l} q_j^{-z_j/2} .
$$
这实际是逐腿 $l$ 范按同刻重复腿合并后的保守乘积。严格地说，所需的是给 b 条腿的乘积分配 $b/l$，逐腿 Hölder 即给 $\prod_j ((l/2)!)^{z_j/l} q_j^{-z_j/2}$，程序中的数不小于它，因为 $(z_j l/2)!\ge ((l/2)!)^{z_j}$。各段 (2) 用尚未读出的总动量与当段指数。以 $\max(g,0)$ 乘最大段长，首段可将 y 提前到本格左端，末段可将 t 推后到本格右端。若仅有两端则用滞后格右端。因此不需假定中间观测与其他变量独立。无中间帧时只需在端点乘早槽。

**真实二次流的高斯范。** [speed.py](speed.py) 对每个 $i\in\{a,c,d\}$ 使用
$$
 U_i=\sum_{\alpha+\beta=i}u_{\alpha\beta}\xi_\alpha\xi_\beta,\qquad
 u_{\alpha\beta}=\frac{(q_\alpha-q_i)q_\alpha+(q_\beta-q_i)q_\beta}
 {50(q_\alpha+q_\beta+q_i)},\qquad \xi=X-.824 e_0 .
$$
由于 $i\ne0$ 无常数缩并。令 M 是实标准高斯上 $\operatorname{Re} U_i$ 的实对称矩阵。Fourier 酉变换及相似变换后 $2M$ 的元素为 $u_{-\alpha,\beta}/q_\alpha$，仅 $\beta-\alpha=\pm i$ 时非零，其中系数里的输出频率对正负相同。沿动量路径算闭行走即得 $(2M)^j$ 的迹。矩母函数为 $\det(1-2zM)^{-1/2}$，故实部第 j 阶累积量为 $(j-1)!\operatorname{tr}((2M)^j)/2$。平移使 $U_i$ 圆对称，偶阶 j 的模长矩为实部矩乘 $2^j/\binom{j}{j/2}$。这里用的是 $\gamma$ 下的 U，仅在 (5) 中和 r 同时收费。

**末端有符号范。** 固定一个历史时，先对保持 i 及每个已读时刻动量多重集不变的群平均末端。物理方程与初始标记等变，故相关不变。将 $c_n H_{A,n}$ 的第 d 阶 Wick 分量的 Gram 矩阵记为 $G^{(d)}$。对一个非降 Fourier 词 $w$，复范平方是 $\prod_j z_j!/q_j^{z_j}$，群平均时轨道系数总和的模平方再除以轨道长。[response.py](response.py)用[三次漂移核](../cubic_control/lift.py)把一条导数腿替换为零至三条新腿，穷举新旧腿缩并。$G^{(d)}$ 包含不同 n 间的内积。对实系数向量 x 和最终 $p\ge2$，标准高斯 OU 超收缩给出
$$
 \left\|\sum_n x_n c_n H_{A,n}\right\|_{p,\gamma}
 \le\left(\sum_d(p-1)^d x^\top G^{(d)} x\right)^{1/2}.
$$
这里用白化后各坐标等速的辅助 OU，时间 $\frac12\log(p-1)$，起始各阶先乘 $(p-1)^{d/2}$。实非负超收缩经核的正性 $|P f|\le P|f|$ 适用于复值。真实时间段仍一律用 (2)。

沿用[六零模 Bernstein 外包](../six/kernel.py)，每通道的统一误差 $\epsilon<10^{-18}$，写 $K_n(w)=\sum_{j=0}^{20}p_{20,j}(w)(B_{jn}+e_n(w))$，$|e_n|\le\epsilon$。每个 j 的二次型先算有符号中心，再加 $\sum_{n,m}|G_{nm}|\epsilon(|B_{jn}|+|B_{jm}|+\epsilon)$。取范后对 21 个控制点算术平均即控制积分，因为 Bernstein 基非负且每一项积分为 $1/21$。幂根由整数幂检验，正指数用 30 阶 Taylor 加 $3/31!$，程序确认参数在 $[0,1]$。浮点只提议 Hölder 指数，选定后全部用有理数重新定价。

## 4　复算、限度与费用替换

[回执](checked.json) 中 C 为 (4) 的高斯中心区间，m 为中心化二范上端。按字段 mark 的顺序，物理区间等于 C 的两端分别减、加
$$
 m_{\rm file}\,\sigma
 + {\tt mark}[0]\sqrt{\mathcal E}
 + {\tt mark}[1]\tau Z^{1/4}
 + {\tt mark}[2]\sqrt Z .                                         \tag{6}
$$
这里的 m 字段与物理质量 2.974 不同。使用[密度联合上端](../density_resolve/split.json) $\sigma\le2.024113017,Z\le5.097033504,\mathcal E\le542.245456$ 和[余速球](../local_residual/paired.json) $\tau\le.136953256$ 的原回执精度，四项按 $10^{-6}$ 分别至多 .215241、.957285、.470473、.273770。

从仓库根运行以下只读命令。

~~~powershell
python -B -X utf8 goal03_dynamic/density_propagate/jerk.py
python -B -X utf8 goal03_dynamic/density_propagate/verify.py --full
~~~

[第二实现](verify.py)还以原 x、y 积分作 1344 点独立确定性交叉核对，以实 Fourier 矩阵对角化及特征值配对复核二次流的 72 个矩范，以固定实场直接相乘复核各导数 Wick 项。该三组数值交叉不替代有理外包。早期 [pilot.py](pilot.py) 与 [probe_cost.py](probe_cost.py) 的浮点筛查没有进入 (6)，直接在 $\mu$ 下先付 $D_i^-$ 四范的原筛查仅动态部分即约 $12.01\cdot10^{-6}$。改进主要来自把相对密度梯度、显式二次流、余速分开，用各自适用的指数保留动量和同一壳预算。

无新增抽样或额外失准事件，条件于上游密度及余速证书。时间和 Wick 核截断误差已含，其他传播分量未计入该区间。初态限定真实稳态，步长限定连续生成元。没有据此将初态差或离散化差设为零，也没有给出任何临界指数。确认集封存，重开和 Gate D 均未通过。
