# 两个旋转力的三维稳态价格

这里用同一真实有限盒上的耦合估计两种力。式中的高斯律只用作比较。所有范数都在未白化的原物理正交坐标中，空间平均取归一 Haar 测度。

## 1　电流与二形式

取 [原漂移](../t228/PROOF.md) $B=-(I+K)X-\Pi X^3/6+.02\Pi|\nabla X|^2$，$K_i=9|i|^2,\ q_i=K_i+2.974$，球 $|i|\le3$。用 $b=.824,\ y=X-be_0,\ Q=K+2.974I,\ D=B+Qy$，$\gamma=N(be_0,Q^{-1})$。在二形式上记 $R_0^{(2)}$ 为高斯 Hodge Laplacian 的逆，令

$$
 H=R_0^{(2)}dB,\quad U=\delta_0 H,\qquad T_A=\iota_A H,\quad A=D-U\ \text{或}\ D.
$$

$d$ 为外微分，$\delta_0$ 为其在 $\gamma$ 下的伴随，二形式内积只数一次无序对。由于 $ddB=0$ 且高斯 Hodge Laplacian 与 $d$ 交织，有 $dU=dB$。下面也逐项核对这一点。令 $v=B-\nabla\log\mu$ 为真实连续稳态电流速度。由 $\delta_\mu H=U-\iota_{D-v}H$、$v-U$ 是梯度、$v$ 与梯度正交及 $H$ 反对称，

$$
 \|v-U\|_{\mu,2}^2=-\langle v-U,T_{D-U}\rangle_\mu,\qquad
 \|v\|_{\mu,2}^2-\langle H,dB\rangle_\mu=\langle v,T_D\rangle_\mu .
$$

第一式将 $\delta_\mu H$ 与 $v-U$ 配对。第二式将其与 $v$ 配对并用 $\langle v,U\rangle=\langle v,v\rangle$。因此第一种力的上端直接控制剩余电流。第二种力的上端给均方电流与旋度配对之差的绝对值上端，另乘 $\|v\|_{\mu,2}$。这两个方向均未使用时间离散化。

上述分部只需平滑正密度、全阶矩及有限 Fisher 信息。也可先作截断。对稳态方程 $\operatorname{div}(\mu B-\nabla\mu)=0$，用截至 $[-M,M]$ 的 $\log\mu$ 乘半径 $R$ 的光滑紧支截止函数测试。在边界的梯度项把 $\operatorname{clip}(\log\mu)\nabla\mu$ 写成 $\nabla L(\mu)$，$L(u)=\int_0^u\operatorname{clip}(\log s)\,ds$，故 $|L(\mu)|\le M\mu$。固定 M 令 $R\to\infty$，边界项由 $\mu(1+|B|)$ 可积而消失，主项 Cauchy 给截断 Fisher 信息至多 $\mu |B|^2$。再令 $M\to\infty$。梯度正交先用于取值截断再空间截断的势，按平方可积梯度去截断。处理 $\delta_\mu H$ 可先对 H 作空间截止，再用 $\|v\|_2<\infty$ 及多项式矩去掉边界。含 $v$ 自配对的反对称项在截止内恒零，无需 $\mu |v|^2 |H|$ 的先验界。

## 2　有序动量核与比较高斯下的精确和

用含正负模的酉 Fourier 表示，实场满足共轭配对，$E_\gamma y_a y_c=1_{a+c=0}/q_c$。记 $P_k=\{(a,c):a+c=k,\ a,c\ \text{在球内}\}$。剩余场腿 $c=k-a$ 及 a 在球内时有

$$
 H_{a,-k}=h(a,k)y_{k-a},\qquad
 h(a,k)=.04(K_a-K_k)/(q_a+q_k+q_{k-a}),
$$

否则 h 为零。分子是 $dB$ 的系数，由二次有序漂移核 $.01(K_a+K_c-K_k)$ 微分后反对称化得到。常数、线性和势的三次项无旋度。分母是一次 Hermite 场腿和两个微分槽的特征值之和。高斯负散度将剩余腿 Wick 升阶，给 $U_k=\sum_{P_k}q_a h(a,k):y_a y_c:$。

写 $V=\sum_i1/q_i$。A 的常数、一次和三次核分别为

$$
 a_0\,1_{k=0}=\left(.02\sum_i K_i/q_i-b(1+V/2)-b^3/6\right)1_{k=0},\quad
 a_1=2.974-1-(b^2+V)/2,\quad -1/6 .
$$

二次核取

$$
 g_D(k,a,c)=.01(K_a+K_c-K_k)-b/2,\qquad
 g_{D-U}(k,a,c)=\frac{q_k g_D(k,a,c)+q_a g_D(a,k,c)+q_c g_D(c,a,k)}{q_k+q_a+q_c}.
$$

此处 g 仅依赖壳，反号不改变值。[check.py](check.py) 对 7009 个有序输入对逐一验证
$g_D-(q_a h(a,k)+q_c h(c,k))/2=g_{D-U}$。右式对包括输出的三个壳全对称，与三次、线性核的对称性一起直接给 $d(D-U)=0$。

在 $T_{A,k}=\sum_{P_k}h(a,k)y_c A_a$ 中，单条 $y_c$ 与 Wick 多项式相乘只有升阶和一次缩并。记 $\tau_k=\sum_{P_k} h(a,k)/q_c$。有序输入 $L=(l_1,\ldots,l_n)$ 的和必须等于输出 k。此时 $:y_L:$ 乘以下列核，无额外阶乘，

$$
\begin{aligned}
 f_0(0)&=a_1\tau_0,\\
 f_1(k;k)&=a_0 h(0,k)+2\sum_{P_k} h(a,k)g(a,c,k)/q_c,\\
 f_2(k;a,c)&=[a_1(h(a,k)+h(c,k))-\tau_k]/2,\\
 f_3(k;L)&=\tfrac13\sum_{i=1}^3 h(k-l_i,k)g(k-l_i,L\setminus l_i),\\
 f_4(k;L)&=-\tfrac1{24}\sum_{i=1}^4 h(k-l_i,k).
\end{aligned}
$$

去腿按槽号，重复腿分别计数。比较高斯的 n 阶平方范为 $n!\sum_{k,L} f_n^2/\prod_i q_{l_i}$。为避免大表，令 $C_s=\sum_{u+v=s}(q_uq_v)^{-1}$，对球外的和也保留。令 $L_a=\sum_w C_{a-w}/q_w,\ G_a=\sum_{P_a}g(a,u,v)^2/(q_u q_v)$。固定 k，展开两份高阶对称核，将被选作 $y_c$ 的槽相同与不同两项分开。对不同槽写 $(a,c),(p,d)\in P_k,\ z=a-d,\ M=h(a,k)h(p,k)/(q_cq_d)$，得到

$$
 E_{3,k}=2\sum_{P_k}h(a,k)^2G_a/q_c
       +4\sum_{P_k^2,z\ {\rm in\ ball}} M g(a,d,z)g(p,c,z)/q_z ,
$$
$$
 E_{4,k}=\tfrac16\sum_{P_k} h(a,k)^2 L_a/q_c
       +\tfrac12\sum_{P_k^2} M C_z.
$$

按十个带符号坐标置换轨道求和，不能将 $K=81$ 的两个轨道混为一个。所有系数和范数平方为有理数。[checked.json](checked.json) 的高斯范数区间为

| 力 | 下端 | 上端 |
|---|---:|---:|
| $T_{D-U}$ | .05196673426897085002 | .05196673426897085003 |
| $T_D$ | .05733893322618958661 | .05733893322618958662 |

## 3　向真实稳态迁移

取[联合生成元耦合](../zero_static/PROOF.md)，$X\sim\mu,\ Z\sim\gamma,\ W=X-Z,\ s=\|W\|,\ t=\langle W,KW\rangle$。以下上端来自[梯度矩](../weighted/PROOF.md)、[位移矩](../ten/PROOF.md)和[二阶非零模控制](../t228/PROOF.md)。这里 $J_6$ 向上取至 $.008664$。二阶采用 $\|W_0\|_2\le.24681$ 与 $\sum_{i\ne0}q_i E|W_i|^2\le.086788$。

| p | $S_p\ge E s^p$ | $J_p\ge E s^{p-2}t$ |
|---:|---:|---:|
|2| $.24681^2+.086788/9$ | .086788 |
|4| .0100941 | .0056003 |
|6| $.4762^6$ | .008664 |
|8| $.7532^8$ | .188755 |

相邻阶之间均作对数线性插值，分别对概率测度与 $t\,d\Pr$ 用 Hölder 即得。无需 W 和 Z 独立。令 $\xi=Q^{1/2}(Z-be_0)$ 为实标准高斯。Wick 生成函数乘以平移因子后，n 阶项的 j 条位移、$m=n-j$ 条高斯腿为

$$
 \binom{n}{j}\sum_{I,L} f_n(k;I,L)\,W_I :\xi_L:/\sqrt{\prod_{l\in L}q_l}.
$$

$I,L$ 是长度 j,m 的有序指标，$W_I$ 是普通乘积。$j=0$ 的部分直接取第 2 节高斯范数。下面对 $j>0$ 给出统一估计。

### 位移权与总动量

取整数 $r\ge2$，$\alpha=1-1/r,\ p=2j/\alpha$。$m=0$ 时以 $r=\infty,\alpha=1$ 处理，程序用 0 表示。按固定位置把 j 条位移分为两组 I 的子串 $A,C$，大小分别为 d 与 $j-d$。除 $(j,m)=(3,1),(4,0)$ 分别取 $d=2,3$ 外，其余取 $d=j$。固定 $\epsilon>0$。定义

$$
 g(A)=\left(\epsilon+\frac1d\sum_{i\in A}K_i\right)^{\alpha d/j},\quad
 g(\emptyset)=1,\qquad R=(J_p+\epsilon S_p)^\alpha .
$$

另组用自己的大小定义。对给定 W，把单腿模方除 $s^2$ 看作概率分布，对独立抽取 d 条腿的平均波数能量用凹性，得
$\sum_A g(A)|W_A|^2\le s^{2d}(\epsilon+t/s^2)^{\alpha d/j}$。零位移时整体平移项为零。故两组加权张量范数的乘积的 $L^{2/\alpha}$ 范至多 $\sqrt R$。令

$$
 L_{A;k,C;l_1\ldots l_m}
 =\binom nj f_n(k;A,C,l_1,\ldots,l_m)
 \sqrt{\frac{R}{g(A)g(C)\prod_i q_{l_i}}}.
$$

将输出与任意单位向量配对并合入 C 侧。矩阵 $M(\xi)$ 以 A 为一侧、$(k,C)$ 为另一侧，用 L 与 $:\xi^{\otimes m}:$ 缩并。Hölder 给该迁移项的 $L^2$ 范至多
$\|\|M(\xi)\|_{\rm op}\|_{2r}$，其中 R 已吸收。每个 $(j,m)$ 的 $r,\epsilon$ 见[回执](transfer.json)。所有算子范数可从实正交坐标复化后计算，Fourier 变换及取共轭对的反号置换不改变奇异值。

将质量 $m!|L|^2$ 对全部有序槽求和得 $P$。对任一组标签，按总动量 u 归箱得 $P_u$。展平 L，以该组和其余槽分别为行与列。动量守恒使各 u 的行块占用互不相交的列块。故 $m!$ 倍的行 Gram 矩阵算子范数至多 $\max_u P_u$，平方 HS 范至多 $\sum_u P_u^2$。对 A 侧用 $\sum A$，对 $(k,C)$ 侧用 $k-\sum C$，对 t 个高斯槽用它们的和。这三种分组会分别使用。$m=0$ 时直接取 A 侧最大箱值的平方根。

### 一条高斯腿

若 $j=1,2$，用 HS 范代替算子范。$M=\sum_i \xi_i M_i$ 在实正交基下有 $\|M\|_{\rm HS}^2=\xi^\top F\xi$。高斯单腿的每个有向动量是一维，故 F 在复化后对角，特征值就是各单腿的 $P_u$，按实维计重，零模一次、每个共轭对两次。记 $m_l=E\|M\|_{\rm HS}^{2l}$，展开 $\prod_u(1-2zP_u)^{-1/2}$ 的对数导数即得

$$
 m_0=1,\quad
 m_l=\sum_{i=1}^l 2^{i-1}\frac{(l-1)!}{(l-i)!}\Big(\sum_u P_u^i\Big)m_{l-i}.
$$

取 $m_r^{1/(2r)}$。若 $j=3$，采用更紧的矩阵界。设 V 为 A 侧和 $(k,C)$ 侧的最大箱值之大者。则

$$
 E\|M\|_{\rm op}^{2r}\le(2r-1)!!\,V^{r-1}P.
$$

证明时用实对称扩张 $Y=\left(\begin{smallmatrix}0&M\\M^\top&0\end{smallmatrix}\right)=\sum_i \xi_i Y_i$。$\|\sum Y_i^2\|\le V$ 由两侧 Gram 分块得到。对 $E\operatorname{tr}Y^{2l}$ 用一次高斯分部，导数落在 $Y^{2l-1}$ 的 $2l-1$ 个位置。对任一位置 $a+b=2l-2$，在 Y 的特征基下用
$|\lambda_u|^a|\lambda_v|^b\le (a|\lambda_u|^{2l-2}+b|\lambda_v|^{2l-2})/(2l-2)$，得 $\operatorname{tr}(Y_iY^aY_iY^b)\le\operatorname{tr}(Y_i^2Y^{2l-2})$。于是 $l\ge2$ 时每步至多乘 $(2l-1)V$。首步 $E\operatorname{tr}Y^2=2P$，而 $\operatorname{tr}Y^{2r}\ge2\|M\|_{\rm op}^{2r}$，即得。

### 两条或三条高斯腿

令 $Z_*=\|M\|_{\rm HS}^2$。Wick 乘积公式给第 $2t$ 阶核为两份 L 沿 A、$(k,C)$、$m-t$ 个高斯槽的缩并再对称化，系数 $\binom mt^2(m-t)!$。记 $P_{u,t}$ 为固定 t 个高斯槽的箱值。对称化为正交投影，利用前述 Gram 的 HS 上界，第 $2t$ 阶核范数至多

$$
 a_t=\frac{\binom mt^2(m-t)!}{m!}\left(\sum_u P_{u,t}^2\right)^{1/2},\qquad a_0=P .
$$

对单个标准正态 G 和概率型 Hermite 多项式有

$$
 E Z_*^r\le E\left(\sum_{t=0}^m a_t\,{\rm He}_{2t}(G)\right)^r .
$$

为证此式，把左边 r 个 Wick 块的乘积按所有无块内配对的图展开。每一图的标量缩并绝对值至多所有顶点核 HS 范的乘积。可依次合并顶点，将两顶点间的全部边一起缩并，此次 HS 范由矩阵乘法不等式控制，无相连边时取张量积。如此不留下自环。右侧一维 Wick 展开的配对数完全相同且贡献非负。程序用
$\mathrm{He}_a\mathrm{He}_b=\sum_l\binom al\binom bl l!\,\mathrm{He}_{a+b-2l}$
递推取 r 次幂的常数项，最后取 $1/(2r)$ 次幂。这里没有假定不同 Wick 阶独立。

## 4　复算及物理界

在根目录依次运行

~~~text
python -B -X utf8 goal03_dynamic/hodge_force/check.py
python -B -X utf8 goal03_dynamic/hodge_force/transfer.py
~~~

第二个程序用[已保存的高斯端点](checked.json)。比较两份标准输出与 checked.json、transfer.json。第二步重新按输出轨道代表枚举无序输入多重集，用第一步的精确核。四阶代表有 199290 项。每行先按 $n!/\prod n_i!$ 和输出轨道数计重。平移时按全部 $\binom nj$ 个标号子集累加，故每个子集再乘一次 $\binom nj$ 即包含核平方的二项系数。A、C 分拆及指定 t 条高斯腿另取位置平均。每个动量轨道箱用总重除以轨道大小还原一箱。盒内有符号三元组按 29 进制编码，枚举核对了 $[-12,12]^3$ 上单射。

正分数幂由整数比较向上舍入至 $10^{-26}$。张量累积阶段把各个非负有理因子转为二进制双精度并检查上包，每次正乘后向上移动一个浮点数。乘 $10^{17}$ 后再上取整用整数归箱，各箱均受总量校验以免有符号溢出。其余正态矩、分块及最终加和为有理运算。按每项已上取整至 $10^{-13}$ 的范数作三角求和，得到

| 量 | 高斯比较范数上端 | 真实连续稳态范数条件上端 |
|---|---:|---:|
| $\|\iota_{D-U}H\|_2$ | .051966734269 | .4421013273336 |
| $\|\iota_DH\|_2$ | .057338933227 | .4538463554981 |

真实稳态结论复用 [weighted](../weighted/PROOF.md) 与 [ten](../ten/PROOF.md) 已计入的辅助高斯表抽样和数值事件，未新增估计族。空间投影是原有限盒模型，Wick 平移到四阶精确终止，不作高斯替代或高阶截断。以上没有初态替换与时间推进，因而不能据此宣称有限步长或指定准备律下的误差已控制。两项均为未条件化的向量范数，单独不判定原相机时序见证的符号或 KL 指数。
