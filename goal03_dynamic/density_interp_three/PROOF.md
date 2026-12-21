# 单末腿卷积的 18 点时间误差

原三维主动稳态的三早槽分支中，18 点核插值和 Gauss 卷积对标记价格产生的误差不超过 **.000007120 微**，使用 [前一轮同一单位](../density_bern_three/PROOF.md) 和原联合球。这里对给定的算子及联合球输入作有理上包。它不含已有大表在浮点运算中的舍入，也不替代初态或时间步误差。

## 1　传播路径和高斯算子范

记 \(x=z/4\in[0,1]\)，\(z\) 为距单个末读数的帧数，\(h=1/250\)。采用 [完整分拆](../density_lag_three_high/REPORT.md)。头三次 Duhamel 插入为 \(U_j\)，第三次后高支用 \(D_{\rm tail}U_3\)。低支额外作一次
\[
 V(4x)=4h\int_0^x e^{-4h(x-u)H}D_{\rm low}U_3(4u)\,du .
\]
记 \(U_4=V\)。在输入 n、输出 m 上，low 保留 \(m\le5\) 且 \(n\le5\) 或 \(m\le3\)，即 \(m\le5\) 与 \((n\le5\ \text{或}\ m\le3)\) 同时成立。tail 取其余。所有插入保持末读数的非零动量。

用 [有理转移表](../density_time_guard/vertex.json) 的非负矩阵 \(M_{mn}\)。在白化占数基上，逐个算子核先把同一消灭和产生多重集的系数合并，再逐项取绝对值。按传递动量分块，HS 平方不随取绝对值而变。分离有序旧槽和新槽的投影及重排包含非负对称化系数，跨反应取三角，故 M 也上包占数基矩阵逐元绝对值的算子范。这允许按路径分配依赖中间频率的标量误差后才取范。

对次数路径 \(m_0=1,m_1,\ldots,m_j\)，除去漂移系数和起始坐标，每条有向路径的时间因子是
\[
 \frac{(4h)^j}{j!}x^j \mathbb E_\alpha e^{-\lambda x},
 \qquad \lambda=\sum_{r=0}^j\alpha_r\,4h\,\Lambda_r .
\]
\(\alpha\) 是标准 j 单纯形上的均匀积分，\(\Lambda_r\) 是当前词的 OU 频率。此式由有序积分改成各段间隔得到。记 \(t_0=4h q_k\)，\(t_r=4h\cdot83.974\,m_r\) 对 \(r>0\)，\(T=\max t_r\)。则 \(4h\Lambda_r\le t_r\)。以下逐路径的标量上界最终乘
\[
 L=\frac{(4h)^j}{j!\sqrt{q_k}}\prod_{r=1}^j M_{m_r,m_{r-1}} .
\]

## 2　精确样值的插值误差

18 个移位 Legendre 节点上，令 \(P(x)=P_{18}(2x-1)\)。其首项系数为 \(\binom{36}{18}\)。在 \(0\le j\le4\) 有
\[
 \left|\partial_x^{18}(x^j e^{-\lambda x})\right|
 \le (18)_j\lambda^{18-j}e^{-c\lambda x},\qquad c=1-\frac{j}{19-j}.
\]
把 Leibniz 公式按剩余幂 \(\ell\) 排列，除去 \((18)_j\lambda^{18-j}e^{-\lambda x}\) 后，系数绝对值为 \(\binom{18}{j-\ell}/(\binom{18}j\ell!)\le(j/(19-j))^\ell/\ell!\)。这里 \((18)_j\) 为下降阶乘。

Hermite–Genocchi 差商是该导数对 18 节点和查询点的均匀单纯形平均，除以 \(18!\)。设 Y 为这 19 个数的均匀重心值。用 \(e^u\ge(1+u/19)^{19}\) 及单纯形负幂恒等式得
\[
 \mathbb E e^{-c\lambda Y}
 \le\prod_{\ell=1}^{19}(1+c\lambda y_\ell/19)^{-1}
 \le(1+c\lambda/19)^{-9}.
\]
第一步的恒等式可由 \(\int_{\mathbb R_+^{19}}e^{-a\cdot u}du=\prod a_i^{-1}\) 分离半径 \(\sum u_i\) 导出。第二步来自 \(\log(1+s y)\ge y\log(1+s)\) 及 18 个节点之和为 9。

因 \(cT\le19/2\)，\(\lambda^3/(1+c\lambda/19)^9\) 单调非减。其余 \(k=15-j\) 次幂对原 \(\alpha\) 积分，利用 \(\mathbb E(\alpha\cdot t)^k=h_k(t)/\binom{k+j}j\)，其中 \(h_k\) 为完全齐次对称多项式，直接由多项式展开及单纯形单项积分得到。故每阶插值缺陷逐点不超过 \(I_{jm}|P(x)|\)，其中
\[
 I_{jm}=\sum_{m_j=m}
 L\frac{T^3 h_{15-j}(t)}
 {\binom{15}j(18-j)!\binom{36}{18}(1+cT/19)^9}.
\]

## 3　离散卷积和无放大的均方传递

对缩放的 18 点 Gauss 公式，\(u^d e^{-a(1-u)-b u}\) 在 \(a,b\in[0,T]\) 时的单位区间误差不超过
\[
 B_d(T)=\frac{\sum_{r=0}^d\binom{36}r(d)_r T^{36-r}}
 {37\binom{36}{18}^2 36!}.
\]
在 j 次插入的最外卷积，输入仍取精确解时，逐路径只需 \(Lj B_{j-1}(T)\)，因 \(x^j\le1\) 且内层单纯形的体积系数由 \(1/j!\) 变为 \(1/(j-1)!\)。记按终阶之和为 \(Z_j\)。同刻项上最后标记时刻的平滑积分也用该式，此处取 \(L B_4(\max\{T,4h\sum_E q_i\})\) 再乘实际积分长度。

将连续真值与离散节点值的插值之差拆成两部分。一部分是第 2 节的 \(I_j|P|\)，另一部分是离散节点误差的 17 次插值。若节点误差逐个不超过 \(\delta_j\)，这后一部分的连续 \(L^2[0,1]\) 范最多 \(\delta_j\)，因为平方至多 34 次，正权 Gauss 积分精确。任意 \(0\le x\le1\) 的子区间 \([0,x]\) 上，该插值的缩放 Gauss 平方和（含 x）仍不大于全区间积分。对 \(P^2\) 也成立，因为它恰为 36 次，Gauss 漏项非负，且 \(\int_0^1 P^2=1/37\)。因此，连续均方范和任意该缩放 Gauss 均方范都有共同上端
\[
 R_j=\delta_j+I_j/\sqrt{37},\quad
 \delta_0=0,\qquad \delta_j=Z_j+4h M_j R_{j-1}.
\]
最后一步使用 Cauchy、OU 收缩和节点权之和 \(x\le1\)。\(M_j\) 取相应次数截面。故无需在每一级乘上全区间 Lebesgue 常数。固定早槽时刻 \(z=1,2,3\) 则使用
\[
 I_j|P(z/4)|+\delta_j\sqrt{\sum_{\ell<18}(2\ell+1)P_\ell(z/2-1)^2}
\]
的逐点上包，第二项为该多项式空间的评价范。

## 4　转入真实标记价格

对原 30 条单末腿曝光词逐个处理。为避免符号混淆，下文以 T 表示实际末帧，b 为最晚早帧，\(t_i\) 为标记所在帧。沿用 [原三种低支项](../density_lag_three_early/REPORT.md)。各项有共同因子 \(10^6|w_T|\)，重复 d 按位置求和。

* 高支与第五次力不早于 b 的低支，分别用 \(M_{\rm tail}R_3\) 和 \(M R_4\)。时刻 r 从 b 到 T，标记积分最长 \(r-t_i\)。换元 \(x=(T-r)/4\) 并用 Cauchy，乘 \(\sqrt{4[(T-t_i)^3-(b-t_i)^3]/3}\)。
* 同刻项的连续段用 \(R_4\sqrt{4(T-b)}/h\) 加上述最后一次 Gauss 误差乘 \((T-b)/h\)。对 \(t_i=0<b\) 再用 \(V(T-b)\) 的逐点误差乘 \(b/h\)。剩余读数用白化乘法 \(n\to n+1,n-1\) 系数 \(\sqrt{(n+1)/q},\sqrt{n/q}\)。中间 OU 均可取收缩上界。缺少标记时，任何尚未乘入的非空真子集动量均非零，因此无常数阶。
* 第五次力早于 b 时仅 \(t_i=0<b\) 存在。对 \(V(T-b)\) 的逐点误差先乘 b 时刻读数，再用 M。面积乘 \(b^2/2\)，剩余零时刻早读数交给真实传播价格。

对真半群段和剩余乘子，给定输入各阶上端 \(v_n\)，未读槽 R、最长帧数 t 和目标范 p，取
\[
 e^{2\cdot40.497ht/p}\sqrt{\sum_n(p_*-1)^n v_n^2}
 \prod_{i\in R}\frac{(\ell/2)!^{1/\ell}}{\sqrt{q_i}},
 \qquad 1/p_*=1/p-|R|/\ell .
\]
这是逐段高斯 Hölder、[真实半群界](../density_propagate/PROOF.md) 和 Gaussian 超收缩的组合。每段指数不小于 p。选 \(\ell=24,32,48\)，中心用 [较早的有理矩](../density_multiplier_t/inputs.json)，以原 [三壳联合球](../density_mark_center/camera_checked.json) 定价。所有输入均对应此前同一物理稳态和同一比较高斯。未添加抽样事件。

## 5　复算

[bound.py](bound.py) 直接读取有理顶点、原曝光词与联合球。根式以整数比较向上取值，指数取 20 次 Taylor 加 \(3x^{21}/21!\)（\(0\le x\le1\)），内部取整向上到 \(10^{-48}\) 或保留分数。[checked.json](checked.json) 的 all.matrix 为三列附加价，all.total 为单独合球后的价格上端，可按三角直接加给原价。[audit.py](audit.py) 重建顶点凭证，核对多项式恒等式，并用 78 位标量卷积与独立的指数差商真值检验含四个插入的两条代数路径，数值核验不作证明。[errors.py](errors.py) 为早期使用全局插值常数的浮点对照，单独报价约 .000742 微，不参与本证书。

~~~powershell
python -B -X utf8 goal03_dynamic/density_interp_three/bound.py
python -B -X utf8 goal03_dynamic/density_interp_three/audit.py
~~~

本项仅核算 18 节点理想算法在连续时间上的离散缺陷。未检验整套原生产表的浮点舍入。未改变统计、初态或时间步条件，未生成轨迹或访问确认集。本结果不能独立判定稳态信号。
