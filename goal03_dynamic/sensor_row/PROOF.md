# 原相机可见漂移对隐藏方向的灵敏度

在三维连续主动稳态 $\mu$ 上，令 O 为原相机可见实正交投影，$H=I-O$。隐藏扰动对可见漂移的线性响应由 $M=O\,DB(X)\,H$ 给出。下表为 $(\mu\|M\|_{\rm op}^p)^{1/p}$ 的解析上端。这里的算子范由实场的空间二范诱导，正负 Fourier 模各计一次。

| p | A | B | A 乘法粗界 | B 乘法粗界 |
|---:|---:|---:|---:|---:|
|2|5.997|5.966|19.668|19.057|
|4|8.004|7.902|35.281|34.185|
|6|13.188|12.976|55.807|54.073|
|8|20.431|20.055|85.281|82.632|
|10|29.582|29.009|117.278|113.634|
|12|40.943|40.127|155.312|150.486|

[正式回执](improve.json)使用相机键下 price[p].upper，p 为字符串。另保留[第一版](price.json)和[一种粗界求法](reference.json)供比较。所有表格均为上端，不能由其比值推断真实物理矩之比。这些边缘范数在原稳态历史中可以用 Hölder 合并，不能当作逐场一致上端，也不能直接代替控制后轨道上的非线性项。

## 1　投影方向和位移展开

沿用[相机几何](../../goal03r4/geometry.py)。$S=\{i\in\mathbb Z^3:|i|\le3\}$，$K_i=9|i|^2$。O 选出 $(1,0,0),(1,1,0),c$ 与三个反向腿，其中 $c_A=(1,2,0),\,c_B=(-2,-1,0)$。H 保留其余 117 个实方向，含均匀模。[已验证的乘法常数](../../goal03r4/steady.py)给任意可见 v、隐藏 z
$$
 \|vz\|_2\le\sqrt\kappa\|v\|_2\|z\|_2,\qquad
 \kappa_A=4.152,\quad\kappa_B=3.898 .
$$
故任意乘法场 f 满足 $\|O f H\|_{\rm op}\le\sqrt\kappa\|\Pi_{\mathcal K}f\|_2$，其中 $\mathcal K=O-H$ 表示可见和隐藏标签的**差集**，这里专指所有 $j-l$ 组成的集合。空间内积归一化。

取 $j\in O,l\in H,k=j-l$，恒有 $k\ne0$。对 $B=-(I+K)X-\Pi X^3/6+.02\Pi|\nabla X|^2$ 求导，得
$$
 M_{jl}=-\tfrac12(X^2)_k-.36\,l\cdot k\, X_k .
$$
主动项的波数取隐藏入射 l，球外 $X_k=0$ 而平方卷积不删。设 $Z=b e_0+G$ 为[同一 Stein 耦合](../stein/PROOF.md)中的比较高斯，$b=.824,\ Q_i=2.974+K_i,\ E G_i\overline G_j=\mathbf1_{i=j}/Q_i$。记 $W=X-Z=d e_0+u,\ u_0=0,\ \rho=\|W\|,\ w=\|u\|,\ T=\langle u,Ku\rangle,\ g=G_\perp$，以及
$$
 a_{jl}=(K_k+K_l-K_j)/50-b.
$$
则 702 个矩阵元逐项满足
$$
 M_{jl}=
 \underbrace{a_{jl}G_k-\tfrac12(G^2)_k}_{P_{jl}}
 + a_{jl}u_k-(Gu)_k-dg_k-d u_k-\tfrac12(u^2)_k . \tag{1}
$$
[固定共轭 Fourier 检查](verify.py)直接对两个原始主动槽分别求导，用整数值复分量核对两部相机 1,404 个条目。各项的概率范数仅用[联合径向和梯度矩](../stein_perp/PROOF.md)以及[扩至 24 阶的同组矩](../grad_y_ext/PROOF.md)。以下没有假设 W 和 G 独立。

## 2　六维 Gram 矩阵的正常序分解

[price.py](price.py)对白化后的 P 使用 $10^{-12}$ 向零取整的有序核。单元动量 k 非零，所以没有 P 内部自缩并。将所有条目的平方和合成一个标量，按[原来的 Gaussian Wick 方法](../grad_y/PROOF.md)得 $\|\|P\|_{\rm HS}\|_p$。若白化核的有序槽数为 $n_1,n_2$，则舍入误差各阶 HS 范至多 $\sqrt{n_j}10^{-12}$，按[Hilbert 收缩图界](../stein/PROOF.md)由一维 Hermite 普通幂上包。该误差同样适用于算子范，在下列非线性计算完成后用 Minkowski 加回。

以 $\widehat P$ 记舍入后的矩阵，令 $L=\widehat P\widehat P^*$。计算 $L_{jt}$ 时，仅同一隐藏标签 l 的两条矩阵元配对。第一条的高斯腿为 $i+h=j-l$，第二条取共轭后为 $-r-v=l-t$。两条二次核之间的不缩并项给四次核，一条缩并给 $4$ 倍 $i=r$ 的贡献，两条缩并给 $2$ 倍的对角常数。线性与二次之间有两种单缩并方式。两条线性给二次核和对角常数。由于 $L_{tj}=\overline{L_{jt}}$ 且 $L_{-j,-t}=\overline{L_{jt}}$，每组只展开一个代表。

[gram.py](gram.py) 合并无序腿后，系数 c 对 n 阶有序核平方贡献 $c^2\prod m_i!/n!$。记每阶 L 的 HS 核平方为 $V_n$，$\operatorname{tr}L$ 的相应值为 $U_n$。逐阶在矩阵空间作正交分解，$L-\operatorname{tr}(L) I/6$ 的核平方恰为 $V_n-U_n/6$。程序核查 $U_n$ 同 702 个标量条目直接求和的结果一致。$D=E L$ 为对角，常数项按真实值使用。

对任一 Hermitian 六维矩阵 L，
$$
 \lambda_{\max}(L)\le
 \min\big\{\|L\|_{\rm HS},\
 \operatorname{tr}L/6+\sqrt{5/6}\|L-\operatorname{tr}(L)I/6\|_{\rm HS},\
 \lambda_{\max}(D)+\|L-D\|_{\rm HS}\big\}.
$$
第二个不等式将单位投影减 $I/6$ 后用 HS 对偶。对 $p=4,8,12$，右侧依次用 $V_n,U_n,V_n-U_n/6$ 和去掉零阶的 $V_n$ 的平方根所给的 Hermite 多项式 $p/2$ 阶矩，各自取界后取小。p=2 直接使用 $E\|L\|_{\rm HS}^2=\sum n!V_n$ 的中心化变体及精确均值，p=6,10 在相邻两项间对矩作对数凸插值。由 $\|\widehat P\|_{\rm op}^2=\lambda_{\max}(L)$ 得[高斯分量](gram.json)。例如 A 的四阶范由 HS 估计 5.092 降到 3.216。

## 3　线性位移的矩阵价格

记 $\mu_k=\#\{(j,l):j-l=k\}$，此处下标表示计数。确定性线性项由
$$
 \|(a_{jl}u_{j-l})\|_{\rm HS}^2
 \le T\max_{k\in S,\ k\ne0}
 \sum_{j-l=k}a_{jl}^2/K_k
$$
给出。由 $T\le81w^2$ 得 $E T^{p/2}\le81^{p/2-1}E w^{p-2}T$。

记 $\mathcal R_{ki}=\sqrt{\mu_k}\,G_{k-i}$，$k\in\mathcal K,\ i\in S\setminus\{0\}$。则
$$
 \|O(Gu)H\|_{\rm op}\le\|O(Gu)H\|_{\rm HS}=\|\mathcal R u\|\le U w,
 \qquad U=\|\mathcal R\|_{\rm op}.
$$
$\mathcal R$ 的 Hermitian 扩张为实高斯线性矩阵。由不同动量正交，方差阵 V 两个块均为对角，分别为
$$
 V_{kk}=\sum_{i:k-i\in S}\mu_k/Q_{k-i},
 \qquad V_{ii}=\sum_{k:k-i\in S}\mu_k/Q_{k-i}.
$$
写 $\sigma=\|V\|_{\rm op}$。[高斯分部的迹递推](../stein_square_review/REVIEW.md)对扩张矩阵 A 给 $E\operatorname{tr} A^{2r}\le(2r-1)E\operatorname{tr}(V A^{2r-2})$。从二阶开始即可用 $\sigma$，从四阶开始可先使用 $\operatorname{tr}(V^2)$。每个非零奇异值出现两次，得到
$$
 E U^{2}\le \operatorname{tr}(V)/2,\qquad
 E U^{2r}\le (2r-1)!!\,\operatorname{tr}(V^2)\sigma^{r-2}/2
 \quad (r\ge2).
$$
第一版对所有 $r\ge1$ 使用 $(2r-1)!!\operatorname{tr}(V)\sigma^{r-1}/2$。

对 $D_g=\|O g H\|_{\rm op}$，除 $\sqrt\kappa\|g\|$ 外可用可见方向的实球面平均。任意单位可见 v，$H(gv)$ 是实中心高斯向量，协方差迹至多 $a=\max_j\sum_{l:j-l\in S}Q_{j-l}^{-1}$，这是对固定 l 用不同 Fourier 动量正交。最大特征值至多 $\lambda=\kappa/(9+2.974)$，这是对任意隐藏单位 z 使用 $\|vz\|^2\le\kappa$。高斯分部给其长度的 $2r$ 阶矩上界 $\prod_{h=0}^{r-1}(a+2h\lambda)$。对每个固定 g，实六维单位球面平均的 $\|H(gv)\|^{2r}$ 至少是最大奇异值的 $2r$ 次幂乘沿主方向的球面矩。因此
$$
 E D_g^{2r}\le\prod_{h=0}^{r-1}(a+2h\lambda)(6+2h)/(1+2h).
$$

## 4　角向混合和二次位移

[improve.py](improve.py) 对 $U w+D_g|d|$ 的 p 次方按二项式展开。第 i 项在乘以组合数前为 $E w^i |d|^{p-i} U^i D_g^{p-i}$。分别选择 $p/r+i/h+(p-i)/l\le1$，位移价格取
$$
 \big\|w^{i/p}|d|^{1-i/p}\big\|_r^r\le
 E[\rho^{r-2j}w^{2j}]\,
 \max_{0\le z\le1} z^{(ir/p-2j)/2}(1-z)^{(r-ir/p)/2}
$$
其中 $0\le2j\le ir/p$，$z=w^2/\rho^2$。可用 $w^2\le T/9$ 对 j 正时的混合矩取小。其余因子用 $\|U\|_h,\|D_g\|_l$。端点直接用纯位移矩。整项也可用两端的 Minkowski 和。对 $|d|w$ 用同一角向公式取 $r=2p,i=p/2$，结果再平方。

对最后一项，取任意在 $\mathcal K$ 上为正、外部为零的权重 x，使用
$$
 C^2=\max_{k\in\mathcal K}\sum_{\substack{i+j=k\\i,j\in S\setminus\{0\}}}
 \frac{x_k+x_{i-j}}{2x_k}.
$$
按 $d(i,j)=2x_{i+j}/(x_{i+j}+x_{i-j})$ 做 Cauchy，$d(i,j)+d(i,-j)\le2$（双零时定义为零），又 $|u_j|=|u_{-j}|$，故 $\|\Pi_{\mathcal K}u^2\|\le C w^2$。第一版取 x 为指示函数，新版用 40 轮整数矩阵乘法选 x。只用最后的显式比值，不依赖迭代收敛。最终上端按 (1) 中的 P、确定性线性、两项联合的随机线性、$du$、$u^2/2$ 依次相加。每项和总和分别向上取整。

## 5　乘法参照及复算

[参照程序](reference.py)对同一物理模型使用逐场不等式
$$
 \|M\|_{\rm op}\le\sqrt\kappa(\|X\|_4^2/2+.36\sqrt{\langle X,KX\rangle}).
$$
主动项将 $\nabla$ 作用在隐藏腿上，其空间频率不超过 9。空间四范中高斯 Z 用固定点非中心正态 $2p$ 阶矩，交换空间与概率积分用 $2p\ge4$。位移取 $123^{1/4}\rho$ 或 $|d|+122^{1/4}w$，来自傅里叶 Cauchy 和二范插值。梯度的高斯部分用 $\sqrt{81/(81+2.974)}$ 乘 122 维实标准高斯半径，余下用 $\sqrt T$。

在仓库根目录执行 python -B -X utf8 goal03_dynamic/sensor_row/verify.py --full。固定场导数检查后，程序在独立解释器重算四份回执并逐项比对。未新增样本、轨迹或确认集访问。没有时间离散或初态近似。本表只约束稳态边缘的可见漂移导数，尚需在目标路径恒等式中另算时间权、相关性和余项，不能单凭该结果推断 KL 正下端或临界标度。
