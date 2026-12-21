# 双早槽的有符号连续时间核

四等分下，原三维连续稳态曝光的双早槽分支单独计价约 **6.789 微单位**。这是对给定浮点 Gram 的计算。求积节点间的正范变化已按多项式处理，时间插值缺陷另见[时间证书](../density_time_guard/PROOF.md)，低秩和舍入仍需另付。

## 相同时间的内积

按[两早槽构造](../density_lag_two/REPORT.md)固定 33 个标签。每个标签指定标记方向、另一槽动量 b、其相对帧和力的整格 k。末次真实力的源取十个滞后节点上有符号的场 \(U_j\)。对各个输出阶 \(1\le n\le10\)，存储对所有实向量 z 同时成立的上包
\[
 \|W^{1/2}\sum_j z_j U_{jn}\|_{2,\gamma}
 \le\sum_\rho\sqrt{z^\top G_{W,n,\rho}z},
 \qquad W=1,N_b,N_{-b}.
\]
这里 \(\rho\) 保留原三角不等式的各项，\(N\) 是傅里叶占数。低阶在同一末词上先带符号合并，输入六阶的回落也并入。其它项先作正交投影或带权 Cauchy，取范之前保留十列之间所有非对角元。对于高支，角向约束和放大的占数权均与 z 无关，先乘时间向量再作正二次型上包合法。详见[占数推导](../density_lag_two_end/REPORT.md)和 [gram.py](gram.py)。对角和旧的逐点原始核比较，低支应一致，高支允许选择同一较松的方向无关上包。每个形状三行十阶共 990 个数组。

记三行右端依次为 \(B_n,C_n,D_n\)。复 Fourier 乘法分产生和消灭，输出阶 \(n+1\) 的上端为
\[
 \left(\sqrt{B_n^2+\min(n B_n^2,C_n^2)}
       +\min(\sqrt{n+2}B_{n+2},D_{n+2})\right)/\sqrt{q_b}.
\]
越界置零，另含一阶消灭。如此构造无权和带权初值。上式的最小值只用于相同 z。

## 解析时间平均

在每个宽 \(1/C\) 的小格，取 z 为十个基函数在该格的九次 Bernstein 第 l 个控制系数。先对有符号的场分解，然后对每个控制向量用[移动权递推和 Beta 均方积分](../density_bern_three/PROOF.md)。该小格第 l 项的正质量为 \(1/(10C)\)。未读 b 之前的段长为 \(h(k-r_b+v)\)，r 是 b 的相对帧。比较普通 Hölder 和移动权界，漂移与显式中心用[产生算符矩](../density_force_p/PROOF.md)。没有对节点间取范后的非多项式直接使用 Gauss 精确性。

[screen.json](screen.json) 的 0 对应十点诊断，1、4、12 对应整个区间、一格四分和一格十二分。价格依次约 6.77402、6.93986、6.78887、6.77566。选 4 的三行矩阵进入下一轮。未对细分结果作外推。对称性、最小特征值和单项式核验只用于查错。各项的二进制舍入、SVD 截断和浮点 Gram 的正性仍是独立问题。

在仓库根目录复算。第二行可以使用保留完整低支和角向缓存的两早槽工作目录，详见[上游缓存生成](../density_lag_two_end/verify.py)。

~~~powershell
python -B -X utf8 goal03_dynamic/density_bern_two/verify.py --all
python -B -X utf8 goal03_dynamic/density_bern_two/verify.py --work $pairdir
~~~
