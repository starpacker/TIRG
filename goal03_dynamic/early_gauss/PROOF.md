# 早端六零模的有符号高斯部分

在原连续三维稳态，保留真实半群的非负性和高斯轨道的相位，可降低六零模早端的正向力费用。结果仍不确定原相机信号的方向。

沿用[早端分部](../early_ibp/PROOF.md)的变量，记
$$
 R_i(s)=\mu[D_i f_i P_sY^6]+2\mu[f_i\partial_{-i}P_sY^6],\qquad
 G_i(z)=2q_iM(s)-R_i(s),\qquad s=.004z .
$$
这里 R 指上式两个期望之和。$f_i$ 去掉一个指定的槽，重复 d 的重数由外核处理。令 $H=.004,.008,.012,.016$。在 $0\le s\le H$ 上，四格 $|R_i|$ 的上端为

|标记|.004|.008|.012|.016|
|---|---:|---:|---:|---:|
|a|.645283|.731114|.830812|.927582|
|d|.633093|.725146|.832245|.934490|
|c|1.328434|1.527512|1.759706|1.981359|

如需在积分时保留符号，[回执](checked.json)的 force_center 给 $R_i$ 的有理中心，rows[j].radius 给该中心的对称半径，已含两倍梯度。rows[j].total 给绝对上端。代入 $G_i$ 时 $R_i$ 取负号。表中未含公共的 $M(s)$。

## 1　把真实半群保留为区间乘子

令 $U=Y^2+.115\|X_\perp\|^2$，由[短时上解](../lag_cv/PROOF.md)
$$
 P_sY^6(X)=\lambda_s(X)\sum_{j=0}^3 {3\choose j}H^{3-j} U^j
 \prod_{r=j}^2(30.41+4r),\qquad 0\le\lambda_s\le1 .
$$
右边去掉 $\lambda_s$ 后严格为正，故可直接定义此商。它在立方群下不变。除 $U^3$ 中系数为 1 的 $Y^6$ 一项外，其余项直接沿用[旧回执](../early_ibp/checked.json)中各项绝对值价格。这里保留乘子直到做完 $Y^6$ 的位移展开。

设 $X=.824e_0+G+W$，其中 G 为比较高斯，$g=G_0$，$d_0=W_0$。仅取 $Y^6 F_i(D;X)$ 展开中不含 $W_\perp$ 的部分，其余部分逐项乘 $|\lambda_s|\le1$，仍用[前向单模方向证书](../mark_drift/forward.json)的 groups 中各 upper 之和。该证书的 [slots](../mark_drift/params.py) 按 $B=b+\sum q_j$ 分组，$B>0$ 恰是有横向位移的全部项。原单列的 base 和全无位移项在此均重新估价。

## 2　方向多项式的精确 Gram 矩阵

不含横向位移时，非零腿用 $G_\perp$，均匀场为 $.824+y$，$y=g+d_0$。取全部 24 个有向入射 $(a,d,d,c)=(a,-a-l,-a-l,a+2l)$，其中 $a,l$ 为正交有向单位轴。按当前标记槽取其波矢 h，令 $f_h$ 表示该入射另外三条腿的高斯乘积。用 $\langle\cdot\rangle$ 表示 24 项的均值。定义
$$
 \begin{aligned}
 A&=\langle f_h G_h\rangle,\qquad
 B=\left\langle f_h \sum_{k+l=h}G_kG_l\right\rangle,\\
 C&=\left\langle f_h\sum_{k+l=h}
 \left(-.412+\frac{K_k+K_l-K_h}{100}\right)G_kG_l\right\rangle,\qquad
 E=\left\langle f_h\sum_{k+l+m=h}G_kG_lG_m\right\rangle .
 \end{aligned}
$$
内部均是非零球上有序和，$K_k=9|k|^2$。所有轨道平均为实数。直接展开 $D_h=B_h^{\rm drift}+q_h X_h$ 得三个实多项式
$$
 T_0=(1.974-.824^2/2)A+C-E/6,\qquad
 T_1=-.824A-B/2,\qquad T_2=-A/2 .
$$
此处使用普通高斯乘积，未先做 Wick 排序，三次项内的自收缩保留在 E 中。目标项等于
$$
 \lambda_s \sum_{m=0}^8 d_0^m P_m,\qquad
 P_m=\sum_{\substack{0\le i\le2\\6+i\ge m}}
 \binom{6+i}{m} g^{6+i-m} T_i. \tag{1}
$$

[orbit.py](orbit.py) 用 $3\,000\,000$ 统一缩放所有力系数为整数。每个复模对只选一正代表。排好正负腿后，以每个正代表的正负次数差为键。计算 $E_\gamma\overline{t_i}T_j$ 时只需保留差完全相等的单项式，其中 $t_i$ 固定一个入射，$T_j$ 遍历全部方向。由群对称，所得正是 $\Gamma_{ij}=E_\gamma T_iT_j$。配对后正负腿各出现 $n_k$ 次的单项式的期望为 $\prod_k n_k!/q_k^{n_k}$，积遍历不同共轭对。a、d、c 三组分别有 5101、4865、4846 对非零乘积。程序检查每个矩阵的对称性，并独立核对
$$
 \Gamma_{22}=\frac{1}{48q_aq_d^2q_c},\qquad
 E_\gamma(T_0,T_1,T_2)=\left(-\frac1{\prod_{j\ne i} q_j},0,0\right).
$$
前式来自各四腿入射的独立相位，后式来自与三条旁腿的全部配对。

## 3　零模位移与乘子的符号

令 $L_m$ 是 $E|d_0^m P_m|$ 的上端。取 $r=2,4,\ldots,14$ 且 $r>m$，$p=r/(r-m)$。先用 Hölder 付 $\|W_0\|_r^m\|P_m\|_p$，位移价格来自[同一耦合](../u_project/checked.json)。若 $p\le2$，任取整数 $0\le k\le\max(0,6-m)$，$1/t=1/p-1/2$，则
$$
 \|P_m\|_p\le\|g^k\|_t
 \left[
 \sum_{i,j}\binom{6+i}{m}\binom{6+j}{m}
 \Gamma_{ij} E g^{12+i+j-2m-2k}
 \right]^{1/2}.
$$
求和只含 (1) 的有效标记，$t=\infty$ 时只用 $k=0$。方括号是精确二矩，g 的奇矩为零。还可逐项用三角不等式，取 $\|g^{6+i-m}\|_p\sqrt{\Gamma_{ii}}$ 乘对应组合数，因为 g 与非零高斯独立。分数阶实高斯矩用相邻偶阶对数凸插值。

$m=8$ 时 $P_8=T_2$。由[四腿条件高斯](../six_static/PROOF.md)，$E T_2^4/\Gamma_{22}^2=31/4$。具体地，去掉常量尺度后，条件方差正比于 $\sum_{e=ij}D_e^2(A_i+A_j)$，三个 $A_i$ 和六个 $D_e$ 是独立单位指数随机变量。该和的均值为 24，二矩为
$6\cdot24\cdot6+2(3\cdot4\cdot6+12\cdot4\cdot5)=1488$。再乘实高斯峰度 3，除以 $24^2$，即得上述比值。对 $2<p\le4$ 用二、四阶插值。

关键是全无位移时 $E P_0=\beta=-15/(2.974^3\prod_{j\ne i}q_j)$，不能把 $\lambda_s$ 与高斯独立化，也不能直接把 $\lambda_s$ 替成 1。由 $|\lambda_s-1/2|\le1/2$ 得
$$
 \left|E[\lambda_s P_0]-\beta/2\right|\le L_0/2 .
$$
因此式 (1) 以 $\beta/2$ 为中心、$L_0/2+\sum_{m=1}^8 L_m$ 为半径。该中心是区间的选取，不是纯高斯真实响应的估计。对 $m>0$ 未假设位移与高斯相位独立。

|标记|旧无横向位移部分|新绝对上端|仍沿用的横向位移部分|
|---|---:|---:|---:|
|a|.078645|.016803|.324959|
|d|.072853|.016466|.303378|
|c|.159729|.021424|.658530|

重算从各组正上端相加，未从已舍入的总上端中减去上端。former 仅展示旧回执中该部分的账面成本差。两倍梯度沿用 [early_ibp](../early_ibp/PROOF.md)。

## 复算

在仓库根运行以下命令，对照 [checked.json](checked.json)。

~~~text
python -B -X utf8 goal03_dynamic/early_gauss/check.py
~~~

使用标准库整数和有理数，正分数幂先试算再以整数幂比较验证上端。没有新增抽样、轨迹、时间步近似或初态转移。真实传播的乘子仍在整个 $[0,1]$ 上放宽，其他历史项和离散启动误差未处理。本证书不提供整部电影的方向判决或 KL 下端。
