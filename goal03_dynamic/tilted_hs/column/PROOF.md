# 分列平方根上端

这是对 [零模条件矩](../PROOF.md) 的独立改良。原估计保留真实条件均值的谱，但所有列使用同一个最大系数。下式保留不同列之间的差别。

对每个给定的 t 区间，给每列 i 选独立的非负数
$$
 \lambda_i\ge\max\left\{\frac1{a_i(a_i+.539)^2},\frac1{4a_i^2}\right\},
 \qquad\max_i\lambda_i\le1 .
$$
由上游逐列 Sylvester 关系，仍有
$$
 \|N\|_{\rm HS}\le\sqrt{F(R)}+\|M-\widetilde M\|_{\rm HS},\quad
 F(R)=\sum_i[(a_i-1)^2+(1-a_i^{-1})R_{ii}+\lambda_i\|Re_i\|^2].
$$
每一列独立完成平方，常数非负，整个根式的 Lipschitz 常数至多为 1。选择依 t 的区间变化，同一区间内 $\lambda_i$ 固定，在相同 K 的一壳中相同。

[rows.py](rows.py) 按矩阵行分壳，对 Hermitian 矩阵行长与同一指标的列长相等。以主程序相同的白化整数核重建每壳的普通实多项式再 Wick 排序，减去该壳的条件中心贡献。原始普通多项式全标签求和后与上游 [热算子](../../stein_noise_review/verify.py) 对照。取全壳权为 1 时，均值、61 个二次核标签及三、四次核的整数平方和均与上游 [coeff.json](../coeff.json) 精确一致。

写 $T_{dj}$ 为第 j 壳的 d 阶有序核。非等权时重建的是 $\sum_j\lambda_j T_{dj}$。对 $d=3,4$ 保存每一壳对 $j\le k$ 的
$$
 (2-\mathbf 1_{j=k})d!\langle T_{dj},T_{dk}\rangle .
$$
三次的内积是 t 的二次多项式，四次是常数。双壳系数先乘 $\lambda_j\lambda_k$ 求和，再按完整区间取上端，避免把不同壳误作正交。二次核逐无向模对求和，合入线性对角项，最后取绝对值。其余链图计数、正态密度证明、坏事件回退与 [主证明](../PROOF.md) 相同。误差仍以原表完整上端付费。

仓库根运行以下两项分别对照 [rows.json](rows.json) 和 [checked.json](checked.json)。

~~~powershell
python -B -X utf8 goal03_dynamic/tilted_hs/column/rows.py
python -B -X utf8 goal03_dynamic/tilted_hs/column/hs3.py
~~~

接口 hs3.bound3 和 hs3.table3 的参数、返回类型与原 hs.bound2 和 hs.table2 相同。对 $(c,L,\delta)=(.12,8,0)$ 的十四阶上端从 .380767 降至 .375209。该步只影响同一高斯比较噪声的上包，不含物理样本、传播或观测预算的变化。
