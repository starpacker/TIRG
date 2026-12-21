# 用六顶点给可见历史中二矩预测的增量定价

在原三维主动连续稳态，整段 .016 时间内，单凭 \(A_-\) 二矩预测的创新增量上界已相当于此前无条件四矩上包的 86%。尚须另计时刻零的条件二矩。本项不计入 KL。

写 \(V=A_-(X_0) A_-(X_0)^\top\)，这里只取反向的多项式部分，观察真实正向可见历史 \({\cal H}_t\)。记 \(M_t=E[V\mid{\cal H}_t]\)。由[初值创新公式](../density_hist_cov/PROOF.md)可逐矩阵元使用
\[
 E\|M_t\|^2=E\|M_0\|^2+
 \frac12\int_0^t E\|\operatorname{Cov}(V,A_+(X_s)\mid{\cal H}_s)\|^2 ds
 \le E\|M_0\|^2+\frac t2
 (\mu|A_-|^6)^{2/3}(\mu|A_+|^6)^{1/3}.
\]
采用条件 Hilbert–Schmidt Cauchy，对两个条件二矩以 3/2 和 3 作 Hölder，再由 Jensen 和稳态得最后一项。仅给定末端可见读数可去掉条件漂移中已知项。正反调换时漂移端会出现未知余速六阶矩，不能直接套用。

## 六个闭合顶点

沿用 [Q 分箱](../density_history_schmidt/PROOF.md)，\(Z=|A|^2/2\) 每个 d 阶白化对称核都只有总动量零。六个顶点的阶 \(d_i\le6\)，顶点间重数 \(e_{ij}\ge0\)，\(d_i=\sum_{j\ne i}e_{ij}\)，无自边。乘数为 \(\prod_i d_i!/\prod_{i<j}e_{ij}!\)。把顶点的阶乘吸收进核。将 r 条槽的总动量记 p，分块矩阵的 Frobenius 范平方上端记 \(Q_{d,r}(p)\)，则两顶点先收缩 r 条边所得核的范上端是
\[
 G_{d,d',r}=d!d'!\sqrt{\sum_p Q_{d,r}(p)Q_{d',r}(p)} .
\]
[第一种程序](graph.c)逐个遍历 22,393,101 个带标号的重数图，取 15 个完美匹配中的最小乘积上端，再除边阶乘。匹配后剩至多三个多槽张量，逐边组作 Cauchy 即可。计算 \(\gamma |A|^6\) 时只需三个顶点，一对先收缩，另一核范用自身 r=0 时 G 的平方根。每个 Z 乘 2。

[第二种程序](reduce.c)另取十种三对三划分。每侧先收缩任一对，再将第三顶点以连接到前两点的所有 r 条边为输入。各总动量块彼此正交，所以该次代价只乘
\(N_{d,r}=d!\sqrt{\max_p Q_{d,r}(p)}\)。
两侧剩余槽一一收缩。先在每侧取三种顺序的最小，再在三对三划分和完美匹配间取最小。按次数降序排序，并按相同次数的重数 m 乘 \(6!/\prod m!\)。程序核对总计数和第一种程序相同。G 和 N 在 \(10^{-7}\) 格向上舍，格整数分别至多 \(10^8,10^9\)。三点乘积至多 \(10^{17}\)，六点至多 \(10^{34}\)。除边阶乘后向上舍整，检查每图小于 \(2^{99}\)，故总计在 128 位内。第一种方法的三个格整数均至多 \(10^{10}\)，总计同样无溢出。

从[第一种](checked.json)到[第二种](step.json)，A 正的 \(\gamma |A|^{12}\) 上端从 107610 降至 48557，A 反从 290340 降至 140800。两次均保留所有缩并。用
\(\mu |A|^6\le\gamma|A|^6+.4251917227372341\sqrt{\gamma|A|^{12}}\)
后正反上端仍分别为 95.346 和 163.148，故增量上端为 1.091217，B 为 1.052882。这个数是所选松弛给出的价格，无法据此否定真实历史预测在小时间内很小。若要在整段获益，需要显式控制起点条件二矩和真实六阶尾。单纯将两个四矩换成高斯十二矩再付全密度半径不足以完成这一步。[test.py](test.py) 是更粗的 Fock 诊断。

~~~powershell
python -B -X utf8 goal03_dynamic/density_hist_increment/pairing.py AB
python -B -X utf8 goal03_dynamic/density_hist_increment/splits.py AB
python -B -X utf8 goal03_dynamic/density_hist_increment/graph.py AB
python -B -X utf8 goal03_dynamic/density_hist_increment/step.py
~~~
