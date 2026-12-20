# 同一耦合下的高阶非零壳矩和混合动量分块

本节只收紧 [STATIC.md](STATIC.md) 的真实静态修正，即试探方案的 $\mu\mathcal Q(A')$。取有限减原点方向，其比较值约 $+1.24512253\cdot10^{-6}$。在下列条件下得到
$$
 |(\mu-\gamma)\mathcal Q(A')|\le 1.311839\cdot10^{-5}.
$$
尚不能证明此项的符号。固定观测条件下，完整传播余量还包含两个动态项。

## 共同费用与导数张量

沿[共同耦合](../zero_static/PROOF.md)、[原六阶及八阶半径](../review/REVIEW.md)与[新增高阶费用](../weighted/moments.json)，令
$$
 s=\|W\|,\quad \rho^2=\sum_i (k_i+\epsilon)|W_i|^2,\quad
 E s^p\le Z_p,\qquad E[\rho^2s^{p-2}]\le R_p=M_p+\epsilon Z_p .
$$
$p=2,4,6,8$。取 $Z_2=.4762^2,\ M_2=.086788$，其余 $Z_p,M_p$ 见[冻结输入的有理摘录](moments.json)。对 $Z_6,Z_8$ 同时取已有半径的幂和新增费用中较小者。高阶非零壳矩和纯径向矩必须可在同一耦合中使用。计算依赖相应的上游辅助抽样、数值假设及新增联合风险。本目录不重复付费或取样。

记 j 阶 Taylor 张量 $T_j(Z)=\nabla^jP(Z)/j!$，其剩余为 m 次 Wick 多项式的部分为 $T_{jm}$。P 为带符号的轨道平均五次多项式。对动量元组 I，用 $g(I)=\epsilon+\sum_{i\in I}k_i/|I|$。一阶时可另用 $J_i$ 替换 $k_i$，取 $\bar B=B+\epsilon Z_2$，B 如[二矩价格](../t228/checked.json)。在一组 $\ell$ 条腿上收缩位移，按 $g^{a/2}$ 加权的输入范数对 $0\le a\le1$ 有
$$
 \left(\sum_{|I|=\ell}g(I)^a|W^I|^2\right)^{1/2}
 \le \rho^a s^{\ell-a}.
$$
这是以 $|W_i|^2/s^2$ 为概率、独立取 $\ell$ 个索引后的 Jensen，不涉及真实壳间独立性。

## 二范和常数块

[程序](moments.py)对 $1\le j\le4$ 在整组取 $a=1$，用 Cauchy 得
$$
 E|T_j[W^j]|
 \le\sqrt{R_{2j}}\left(\sum_m E\|T_{jm}/\sqrt g\|^2_{\rm HS}\right)^{1/2}.
$$
一阶使用 $\sqrt{\bar B}$。若 $m=0$，$j\ge2$，可另按 $\ell=\lfloor j/2\rfloor$ 和 $j-\ell$ 分左右两组 L、R。除以 $\sqrt{g(L)g(R)}$ 后的确定矩阵沿两边的相反总动量分块。取最大块 HS 范数，乘
$$
 E[\rho^2s^{j-2}]\le (R_{2\ell}R_{2j-2\ell})^{1/2}
$$
即足够。$j=4,m=1$ 可沿[高斯矩阵第四迹](STATIC.md)改用每侧 $a=1/2$，乘 $\sqrt{R_6}Z_4^{1/4}$，因为
$E[\|T\|_{\rm op}\rho s^3]\le\sqrt{E\rho^2s^4}\|s\|_4\|\|T\|_{\rm op}\|_4$。
在这些均成立的上界中取小，得到 [moments.json](moments.json)。

## 随机矩阵的第四迹

[混合分块](cross.py)在 $j=2,3,4,\ m>0$ 时同样分左右两组。记
$$
 A(Z)=T_{jm}(Z)/(g(L)^{a_L/2} g(R)^{a_R/2}),\qquad
 (a_L,a_R)=
 \begin{cases}
 (1/2,1)&j=3,\\
 (3/4,3/4)&j=2,4 .
 \end{cases}
$$
两侧的幂合计 $3/2$。于是
$$
 E|T_{jm}[W^j]|\le
 (\operatorname{E tr}(A A^\top A A^\top))^{1/4}
 \begin{cases}
 (R_2^2R_4)^{1/4}&j=2,\\
 R_4^{3/4}&j=3,\\
 (R_4R_6^2)^{1/4}&j=4.
 \end{cases}
$$
由 $E\|A\|_{\rm op}\rho^{3/2}s^{j-3/2}$ 作 Hölder 后，所需分数阶 $E\rho^2s^{4j/3-2}$ 用相邻两偶阶对数凸插值。常数块仍用上一节的直接估计。

在实正交坐标下把 m 条余下腿按精度白化，写
$A_{L,R}=\sum_O U_{L,R,O}:\xi^O:$，$\xi$ 为独立标准实高斯，U 对 O 的 m 条腿对称。所有确定矩阵及张量的酉 Fourier 变换保持 HS 范数。令 $V=\sqrt{m!}\,U$，则 $\|V\|^2_{\rm HS}=E\|A\|^2_{\rm HS}$。对 V 的某种二分 C，把第一组作为行，第二组作列。总动量约束使该矩阵只连接相反总动量的行列。记
$$
 B_C(p)=\sum_{\text{第一组总动量}=p}|V_{\cdots}|^2,\qquad
 D_C=\sum_p B_C(p)^2 .
$$
这个 $D_C$ 是该二分矩阵的 Schatten 四范四次幂上界，因为每个动量块的四次奇异值和至多为二次和的平方。记 $D_{R,x}$ 对应 R 组加 x 条白化腿作行，$D_{0,z}$ 对应仅 z 条白化腿作行。按总动量互补有 $D_{L,y}=D_{R,m-y}$。

在迹的四个顶点内依次标记 $1,2,3,4$。每顶点的 m 条高斯腿来自同一 Wick 块，不能在顶点内配对。每顶点次数均为 m，故边 $12,34$ 上各有 x 对，$14,23$ 上各有 y 对，$13,24$ 上各有 z 对，且 $x+y+z=m$。此类匹配数为 $(m!)^4/(x!y!z!)^2$。对固定匹配，先沿 $12,34$ 收缩。两两共享的是 R 组和 x 条高斯腿，得到两个 Gram 矩阵。其余收缩即一个指标置换后的内积，由 Cauchy 及上节的 Schatten 界至多 $D_{R,x}$，此处使用 V。换成另两种相对边先收缩同样有效。因此
$$
 E\operatorname{tr}(A A^\top A A^\top)
 \le \sum_{x+y+z=m}
 \binom{m}{x,y,z}^2
 \min(D_{R,x},D_{R,m-y},D_{0,z}) .
$$
组合数已扣除从 U 换到 V 的 $(m!)^2$。该处理允许白化腿和位移腿共同分组，保留 Wick 交叉配对，没有将高斯与位移假设为独立。

## 逐块整数实现

对每个动量轨道，记轨道总系数为 C，轨道大小 o，模的重数为 $n_i$。从 $d=j+m$ 条有标签腿中选 j 条，再从中选 $\ell$ 条进入 L。固定选择贡献的未加权 $B_C$ 总量为
$$
 \frac{|C|^2\prod_i n_i!}{o\,j!\binom{j}{\ell}}
 \prod_{i\in O} Q_i^{-1}.
$$
这正是[二范公式](STATIC.md)中展开系数后的各项，再均分左右排列。由 Wick 对称性，选 x 条高斯腿时再除 $\binom{m}{x}$，重复的相同标签仍逐项计数。按轴群对称，还要除所得动量 p 的轨道大小。最后除 $g(L)^{a_L}g(R)^{a_R}$。程序对加法项和有理幂按 $10^{-42}$ 向上取整，四次根与其它根用整数幂比较。不同 $\epsilon>0$ 是同一组矩的确定推论，故可按每项选择较小上端。

|位移阶 j|二范及常数块|加入混合分块|
|---|---:|---:|
|1|5.185431|5.185431|
|2|5.122609|4.449536|
|3|19.871761|1.590866|
|4|5.016907|1.790322|
|5|0.102229|0.102229|

单位 $10^{-6}$。按未缩写上端加总见 [cross.json](cross.json)。这里使用的原点方向与[能量试探](../energy/PROOF.md)相反。试探界中的静态正预算不能直接减去上述比较值。必须同时保留这里的迁移幅度，以及未控制的 $\mu[v\cdot(E+\mathcal D^{(1)}R_0^{(1)}A')]$。

从仓库根按顺序运行以下两条，标准输出分别与同名 JSON 比对。后一步读取前一步的 JSON。
~~~text
python -B -X utf8 goal03_dynamic/triangle2/moments.py
python -B -X utf8 goal03_dynamic/triangle2/cross.py
~~~

## 单独核验一个静态遗漏系数

仍以 $P=\mathcal Q(A')$ 为对象。稳态分部给 $(\mu-\gamma)P=\mu\mathcal D^{(0)}R_0^{(0)}P$。单取右端的高斯均值时，Wick 阶 d 的单项 M 只与 $d-1$ 阶比较力配对。轨道系数和为 C 时贡献为
$$
 \frac{C(d-1)!}{Q(M)\prod_{i\in M}Q_i}\sum_{i\in M}Q_i b_{M\setminus i}.
$$
这里 $b$ 是 [STATIC.md](STATIC.md) 的有序 Wick 核，零阶补为
$.02\sum k_i/Q_i-.824(1+\sum 1/(2Q_i))-.824^3/6$，五次输入没有配对。程序 `python -B -X utf8 goal03_dynamic/triangle2/first_omitted.py` 给该高斯均值在 $[-7.530926687420,-7.530926687419]\cdot10^{-8}$ 内，详见[逐阶表](first_omitted.json)。这只是遗漏的静态部分中的一个系数，没有控制 $(\mu-\gamma)\mathcal D^{(0)}R_0^{(0)}P$，也不是总响应的下一阶。上述绝对迁移界已经覆盖静态整体，不能再次加减此系数。
