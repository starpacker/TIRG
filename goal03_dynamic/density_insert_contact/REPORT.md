# 首标记 OU 投影的接触校正

对原三维主动盒，未标记读数与末次漂移交换时产生的接触项符号可独立复核。按同一九点频率网格比较，加入接触项后，一至四阶 20,362 个空间轨道的分方向分阶高斯二范差最大为 \(2.40\,10^{-14}\) 以下。九点插值与直接代入 OU 频率的差可达 \(2.86\,10^{-4}\)。这些数值筛查仅检验传递顺序、配对、归一化及插值损失，不能证明真实驱动下时间方向的符号或临界指数。

## 1　带读数的末次漂移

沿用 [首标记的滞后恒等式](../density_lag_sum/REPORT.md)。前两次漂移与未来读数给定时刻 \(x=p+u\) 的 Wick 多项式 \(U(x)\)。第三次漂移为 \(\sum_j D_j\partial_j U\)，\(\partial_j\) 是对 Fourier 坐标 \(X_j\) 的形式导数，\(D_j\) 是相对 OU 漂移的乘法系数。零模用 \(X_0-.824\)，全场有 123 个波矢，\(q_j=2.974+9|j|^2\)。标记为早读数集合 \(E\) 中一个位置 \((i,t_i)\)，未标记早位置集合为 \(B\)。沿 \(0\le l\le x-t_i\)，对每个 \(b\in B\) 定义

\[
 \zeta_b=\exp(2h q_b\min(l,x-t_b)),\quad A_b=\partial_{-b}/q_b,\quad
 C_b=X_b-A_b,\quad T_b=\zeta_b C_b+A_b.
\]

这里 \(h=.004\)，所有读数非零。由 Leibniz 法则，
\(T_b(D_jv)=D_jT_bv+(1-\zeta_b)(A_bD_j)v\)。
各早腿无相反对，故这些 \(T_b\) 彼此交换。标量系数依赖终词频率，在确定输出之后逐词取值，不在乘法中推进一个谱算子。扣除 [无接触部分](../density_insert/insert.py) 后，对每个 j 的余项恰为

\[
 \sum_{\varnothing\ne S\subseteq B}
    \prod_{s\in S}(1-\zeta_s)\,(A_S D_j)
    \prod_{r\in B\setminus S}T_r\,\partial_jU,\qquad A_S=\prod_{s\in S}A_s.
\]

\(B\) 最多两个位置，所以余项中最多另有一个 r，取产生或消去之一。若没有未标记腿则和为空。\(E\) 有两条相等 d 时标记与接触仍按位置选择。每个位置只可作一次选择。消去作用在删去导数槽后的旧词上，不能再用已删槽。此后相对漂移与旧词作普通乘积，包括漂移与新产生的 r 的所有可能配对。

记未接触位置中选为产生的集合为 \(K\)。[screen.py](screen.py) 将 [joint.moment](../density_lag_sum/joint.py) 的结果以
\(\sum_{J\subseteq S}(-1)^{|J|} M_{K\cup J}(\lambda)\) 合并，其中

\[
 M_L(\lambda)=h\int_0^{x-t_i}
  e^{-h\sum_{b\in E}q_b(x-t_b)-h(\lambda-q_i)l}\prod_{b\in L}\zeta_b\,dl .
\]

对相同槽选择先有符号累加时间词及格子，再估范。使用原十点时间表及原微单位，不再乘 \(h\) 或时间反演因子。

漂移的有序 Wick 核为 \(b_1=1.974-.824^2/2-\sum_j q_j^{-1}/2\)，
\(b_2(k,t)=-.412-.18k\cdot t\)，\(b_3=-1/6\)。常数经一次接触后消失。对有序新腿 \(V\) 长 n，\(n+|S|\le3\)，\(j=\sum V-\sum S\) 也须在球内，

\[
 F_{j;V}=\frac{(n+|S|)!}{n!\prod_{s\in S}q_s}b_{n+|S|}(-S,V),\qquad
 G_{j;V}=\sqrt{\frac{n!}{\prod_{k\in V}q_k}}\,F_{j;V}.
\]

以上阶乘来自有序导数选择，含重复腿。以一条接触为例，二新腿核为 \(-1/(2q_s)\)。未配对时不同新腿的无序系数为 \(-1/q_s\)，相同新腿为其一半。与一条旧腿 v 配对后系数为 \(-1/(q_s q_v)\)，与两条指定的不同位置 v,w 配对后系数为 \(-1/(q_s q_v q_w)\)。后一情形即使两位置波矢相同仍用该系数。[signed.c](signed.c) 按这三个互斥情形展开。

## 2　全阶投影上包

Wick 词 H 的方差为 \(\nu_H=\prod_k m_k!q_k^{-m_k}\)。前驱表以各早腿逐一固定的空间稳定子压缩，系数为轨道和乘 \(\sqrt{\nu_H/o_H}\)，其中 \(o_H\) 是轨道大小。若只考察标记 i 的不变分量，再平均到固定 i 的较大稳定子是正交投影。估上包可在此前计价。逐词重建先除去前驱归一，再把同一较大轨道的系数加在一起，按新轨道方差计算二范。

给定 H，指定被删导数位置 j 后的词为 L。将其余读数处理成旧词 O，长 m。旧张量二范平方中每个导数位置的倍数为 \(q_j\)，若 r 产生，再乘 \((1+m_r(L))/q_r\)，若 r 消去，乘 \(m_{-r}(L)/q_r\)。这是导数重数与新旧阶乘方差比合并的结果，随相同 j 的各导数位置相加。对固定 j 和产生或消去类型，给定 O 能唯一恢复 H，不同 H 不会在这一列相干叠加。

令 \(u\) 为 O 与 n 条新腿的配对数，终阶 \(d=m+n-2u\)。单位高斯对称张量的乘积公式给出因子
\[
  {m\choose u}{n\choose u}u!\sqrt{\frac{d!}{m!\,n!}}.
\]
先在最终对称化前求范。O 的每个 u 元位置子集 C 占旧张量平方范的 \(1/{m\choose u}\)，这来自均匀排列，遇到同波矢仍按位置数。余下旧腿为 R，新生未配对腿为 V。对于固定有序的 R,V，将 j 与有序 C 的和用 Cauchy 估计。力侧价格为
\[
  K(V)=\sum_{j,C:\ \sum V=j+\sum S+\sum C}|G_{j;-C,V}|^2 .
\]
旧侧仅保留同一动量条件下可能的 C,j，并代入共同的 \(\lambda=\sum_{k\in(R,V)}q_k\)。将旧侧平方和乘 K(V) 再对 R,V 求和。频率乘子依赖的是输出，因此也可同时加入 \(\lambda^{\pm1/2}\)。动力学范围为 \(1\le d\le7\)，因总动量为 \(-i\ne0\)，真频率落在 \(0<\lambda<588\)。最后对同 d 的各来源取三角和，跨 d 用正交和。

[blocks.py](blocks.py) 与 [block.c](block.c) 实施这一限制。没有收缩时按 j 与新腿总壳号查表。只有一条新腿存活时其动量唯一。全部新腿收缩时必须检验剩余动量为零。程序分列 \((n,u)=(0,0),(1,0),(1,1),(2,0),(2,1),(2,2)\)。若不限制动量而逐整张量相乘，得到 [screen.json](screen.json) 的较松上包。

对固定时间点、标记和 S，滞后被积式的符号由 \((-1)^{|S|}\) 决定。故接触组合函数 \(g(\lambda)\) 满足
\(|g^{(18)}|\le(4h)^{18}|g(0)|\)。
[0,588] 上十八个第一类 Chebyshev 零点之节点多项式最大绝对值为 \(2(588/4)^{18}\)。插值误差至多
\[
  2(588h)^{18}|g(0)|/18!.
\]
各时间点及原始列的绝对系数在求和前单独取出，避免抵消影响尾项。此解析界针对给定浮点时间表的理想变换，未包住浮点运算本身或上游求积误差。

[block.json](block.json) 的分方向二范上包筛查如下。前三列为假设固定频率，第四至六列代入实际终词频率并已计上述插值余项。末列单列第四列中的余项。

|方向|150|30|300|OU|负半次幂|正半次幂|插值余量|
|---|---:|---:|---:|---:|---:|---:|---:|
|a|.07412|.11044|.07224|.10717|.02268|.76124|1.57e-8|
|c|.01797|.04198|.00578|.03225|.00463|.24443|1.34e-8|
|d|.13095|.14654|.11880|.12453|.01719|1.21109|3.26e-8|

## 3　逐词实测与独立审计

[signed.py](signed.py) 对全部输入直接求出一至四阶接触系数。一份使用上述十八点，另一份使用 [无接触程序](../density_insert/actual.py) 相同的 [0,756] 九点网格。[direct.py](direct.py) 则调用未交换的 [mark.c](../density_lag_sum/mark.c)，先对原词施加漂移再插入早腿，保留全阶来源，按相同九点及直接代入真实 \(\lambda\) 两种方式计算。下表是每个方向一至四阶的最大分阶差及四阶总范，逐阶明细在 [direct.json](direct.json) 和 [signed.json](signed.json)。

|方向|轨道数|未加接触最大差|同格加回后最大差|九点与直接频率最大差|直接四阶范|
|---|---:|---:|---:|---:|---:|
|a|3521|.0108971|1.52e-14|.00018631|1.66823750234|
|c|10453|.0047839|3.03e-15|.000000850|.03785301038|
|d|6388|.0099390|2.40e-14|.00028581|2.48329528177|

两种顺序共享前两次插入、空间格与时间表，故这种比较只能发现末次漂移、有符号接触和读数重排中的不一致。另由 [audit.py](audit.py) 在受限字母表上按有理数逐项复算 84 组共 3458 个交换系数恒等式，并在全 123 模上检查 76 个有理漂移输入、7044 个输出。常数与一次频率试函数的实测范均小于分块上包，最大比约 .866。这些小例不依赖前驱浮点表。

文件 acontact、ccontact、dcontact 为小端 Qdd 记录，分别为轨道标签、十八点接触、九点接触。aold、cold、dold 的两数依次为未交换直接频率值与九点值。标签的最高字节为阶数，其余自低位每七比特存一条从零计数的波矢索引，末腿在最低位。before.npz 是原三份无接触 actual 文件提取的低四阶 Qd 行，来源全文件的 SHA256 在 signed.json 和相邻的 actual_*.json 中。各文件均为压缩轨道和，未乘方差因子。

## 4　复核与重建

在仓库根执行。第一条只依赖 NumPy 和本目录保存的结果，独立枚举空间群、轨道和方差。第二条需要项目 Python 环境与 C 编译器，使用 CC 或现有 Zig。两条都不需要原始临时表。

~~~powershell
python -B -X utf8 goal03_dynamic/density_insert_contact/verify.py
python -B -X utf8 goal03_dynamic/density_insert_contact/audit.py
~~~

完整重建沿用 density_all_pre/cache_end.py 的 TIRG_PRE_D3 缓存。下面用新临时目录暂存无接触结果，若已有同源 actual 文件可直接把变量设到对应目录并跳过 foreach。

~~~powershell
$dir = Join-Path ([System.IO.Path]::GetTempPath()) ([System.IO.Path]::GetRandomFileName())
New-Item -ItemType Directory -Path $dir
foreach ($i in 'a','c','d') {
    python -B -X utf8 goal03_dynamic/density_insert/sample.py $i 9 $dir
    python -B -X utf8 goal03_dynamic/density_insert/small.py $i $dir (Join-Path $dir ($i+'small'))
    python -B -X utf8 goal03_dynamic/density_insert/actual.py $i $dir (Join-Path $dir ($i+'actual'))
}
python -B -X utf8 goal03_dynamic/density_insert_contact/screen.py
python -B -X utf8 goal03_dynamic/density_insert_contact/blocks.py
python -B -X utf8 goal03_dynamic/density_insert_contact/signed.py $dir
python -B -X utf8 goal03_dynamic/density_insert_contact/direct.py $dir
python -B -X utf8 goal03_dynamic/density_insert_contact/verify.py --actual $dir
~~~

严格哈希复核需要相同浮点环境。signed.py 与 direct.py 加 --save 和一个空目录可另存工作表，默认只比较结果。此项没有新增抽样或真实轨迹，未解封确认数据。上游压缩舍入、十点求积、频率变换浮点误差、其他扇区及原始初态和离散步误差尚未共同付费。不能由此判定 Phase 03 重开或 Gate D 通过。
