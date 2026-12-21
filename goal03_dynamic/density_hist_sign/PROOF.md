# 两槽异号积的整数扣除

A 反向漂移的五阶核几乎全为正。对最重的一类八阶和九阶图，保留两槽配对的符号分别只降低约 .000027 和 .000026。较低次顶点的抵消更明显。将所有两槽匹配合用，原 \(n=8,\ldots,12,\ \lambda\ge144\) 高斯平方质量上端降至 A 正 .833937、反 1.837934 和 B 正 .809646、反 1.753954。结果只修正[历史四矩](../density_hist_blocks/PROOF.md)的一个代价，不是对真实反向余速或 KL 的独立判定。无物理样本和确认集访问。

## 一　带符号的真实系数

沿用原正反漂移 \(A_\pm\)，令 \(Z=|A_\pm|^2/2\)，\(F=4{\cal R}Z^2\)。记白化 Wick 词 H 的 Z 系数为 \(z_H\)。原非负整数 \(V_H\) 满足 \(10^8 |z_H|\le V_H\)。对 \(d=2,\ldots,5\) 采用[低阶输入](../density_hist_control/low.py)的同一误差区间 \(10^9 z_H\in[v_H-e_H,v_H+e_H]\)，取
\[
 L_H^\pm=\left\lfloor (\pm v_H-e_H)_+/10\right\rfloor .
\]
每个位置最多一个符号的 L 非零，非零便证明真实符号，且 \(L_H^++L_H^-\le10^8 |z_H|\)。六次项只来自两组负三次核相乘，所有符号非负，直接取[原整数表](../density_history_filter/moments.py)的 L 为正下端，两向同值。

对[共同奇偶分块](../density_hist_blocks/PROOF.md)式 (1)，把 \(K^e_{a,2}\) 看成输入振幅的二次型，用完全相同的标签、位置重数和分母，计算
\[
 P=K[L^+]+K[L^-],\qquad N=K[L^++L^-]-P.
\]
它们分别是两个同号因子和两个异号因子的非负乘积下端。对两槽，固定分区方向、阶、标签后，记原式 (1) 的非负上包为 \(C_0\)。按同一个点积的指标次序计算
\[
 \Delta=\sum_{p(A)=p(B)=v}m_A m_B
 \left(P_a(A,B;u)N_b(gA,gB;gz)+N_a(A,B;u)P_b(gA,gB;gz)\right).
\]
真实有符号平方范的分子不超过 \(C_0-2\Delta\)。证明只需逐个看四因子积。原绝对值乘积上包减去真实有符号乘积，遇到负积至少为两倍真实绝对值，其余皆非负。由此可以扣除上式的两倍。对其他槽将原上端直接保留。这些是各侧收缩后的非负平方范上端，允许沿用逐图逐格的三个匹配取小。图本身可以有符号，对其取绝对值上包仍然合法。

[signed.c](signed.c) 用同一个整型两槽核分别装载 L、正部和负部，P、N 及所有正的部分和逐元素不超过旧 Gram 上包，继承其 64 位单元和 128 位点积界。[sign2.py](sign2.py) 检查所有 \(2\Delta\le C_0\)，将 \(\Delta\) 的无符号低、高 64 位存成 npz。每个相机 8 种相对方向的 9×9 张表，每张 512 格。[audit.py](audit.py) 在确定性的异号小场上另用标签位置逐项枚举异号积，648 张表全部相同，含 6039 个非零单元。

## 二　两套频段扣费互相独立

[reprice.py](reprice.py) 按新匹配上包计算每阶有符号源质量 raw。对[低频表](../density_hist_eight/PROOF.md)的轨道记录 \([H,o_H,v_H,e_H,a_H]\)，此处的 v、e 为 F 的轨道整数而非前节的 Z 整数。记
\[
 d_s(H)=\frac{16m_H}{o_H\,10^{36}}(|v_H|-e_H)_+^2,\qquad
 d_a(H)=\frac{16m_H}{o_H\,10^{36}}a_H^2 .
\]
第一项是有符号质量下端，第二项是逐词绝对化后质量下端。二者不能交替使用。[checked.json](checked.json) 的数组下标都是 \(n-8\)。

* high_signed 从新有符号上端扣除 \(\lambda<144\) 的 \(\sum d_s\)。
* high_envelope 从旧非负图上包扣除 \(\lambda<144\) 的 \(\sum d_a\)，直接复用[已核验值](../density_hist_blocks/checked.json)。
* high 对两者按阶取小。high_total 是各阶取小后总和的上端。每个显示值按 \(10^{-21}\) 上舍入。

若有一组新增且不重复的高频词 \(J_n\)，可给剩余量使用
\[
 \min\left\{{\tt high\_signed}[n-8]-\sum_{H\in J_n}d_s(H),\
 {\tt high\_envelope}[n-8]-\sum_{H\in J_n}d_a(H)\right\}.
\]
不能直接从 high 或 high_total 扣 \(d_a\)。后一式单独记账的词自身还须用真实有符号区间收费。

## 三　诊断和复算

[量级表](quality.json)的五阶负质量比例按逐词有符号区间对分子分母反向取端点。A 正比例在 .164793 和 .164800 间，A 反在 .0000160335 和 .0000160385 间。按边 12、13、14、23、24、34 计数，选八阶内部边为 1、2 且四条外边全 2 的两张图，九阶内部边均为 1 且外边为 2、2、2、3 的四张图。它们的顶点次数均为 5、5、6、6 的排列。

|方向|八阶旧值|八阶两槽|九阶旧值|九阶两槽|
|---|---:|---:|---:|---:|
|A 正|.066147|.061716|.066422|.063056|
|A 反|.129469|.129442|.131203|.131178|

这些是图上端的变化，未将其解释为真实质量差。没有为三槽重建有符号矩阵。从仓库根运行下列命令，第一行 Python 只用存档，最后一行独立从原漂移重建异号积。原生编译与三轴奇偶表使用同样的环境。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_sign/reprice.py
python -B -X utf8 goal03_dynamic/density_hist_sign/quality.py
python -B -X utf8 goal03_dynamic/density_hist_sign/audit.py
python -B -X utf8 goal03_dynamic/density_hist_sign/sign2.py
~~~
