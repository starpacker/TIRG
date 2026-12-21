# 单早标记 A1 的分段积分

本目录把第三次漂移后的单早端分支重排成**带符号向量场**的九次表达。只在这一表达上给出解析上界的浮点估值。压缩和舍入见后续独立费用，时间插值和原始表另计。目标是原相机三维连续稳态传播余项，单位仍为微量。这里没有估计临界指数，也没有新增物理数据。

## 九次值的直接积分

每个单位时格 k 上十个 Gauss 点为 \(u_j\)。若 \(F_{k,j}\) 是在这些点的完整场，则
\[
 F_k(t)=\sum_{j=1}^{10}L_j(t)F_{k,j}
       =\sum_{\ell=0}^9 b_{9,\ell}(Nt-r)
                     \sum_j B_{r,\ell j}F_{k,j},
 \qquad r\le Nt\le r+1,\quad N=16 .
\]
这里 \(L_j\) 是 Lagrange 基，\(b_{9,\ell}\) 是 Bernstein 基。[系数计算](bern.py) 从常数 1 逐次乘 \(L_j\) 的九个线性因子。乘入端点值为 \(a,b\) 的仿射函数时，次数升至 d 的第 \(\ell\) 项为
\((d-\ell)a c_\ell/d+\ell b c_{\ell-1}/d\)，越界项为零。程序用 0 至 9 次单项式逐一复核。Bernstein 基非负，单项基积分为 \(1/(10N)\)，所以对每一控制场只需在格右端支付 [传播增长上端](../density_propagate/PROOF.md)，积分时加相同权。这里插值的是场本身，求范发生在组合各节点之后。

每个方向 a、d 和各个滞后格分别计算。没有 c 的单早标记。第四次漂移前的 Wick 阶记 m，输出阶记 n。

* \(m\le6\) 保留全部有符号交叉。对每个 \(n,k\) 做十节点 Gram \(Z\)，控制能量为 \(BZB^\mathsf{T}\) 的对角。[低阶](cross_low.py) 按 [单早六阶算法](../density_lag_onepair/METHOD.md) 合入同一目标词，再将逐点乘积改成外积。第六阶由已有 C 代码的下三角直接重组。[高阶](cross_high.py) 在共享旧槽内积中替换同格乘法为外积，七阶的两种新生腿次序用最终对称化补齐。全量 30 个节点每阶对角与原计算两方向最大绝对差小于 \(8.6\times10^{-14}\)。[独立小例](verify.py) 对确定性非恒定序列取固定线性组合，直接逐词枚举七、八阶输出，12 个二次型的相对差均小于 \(1.2\times10^{-13}\)。
* \(7\le m\le9\) 采用 [角向矩](../density_reflect_high/DERIVATION.md) 与 [累计动能约束](../density_lag_oneouter/major.py)。每个角向账本使用全部十点线性组合后的时间向量 B T。以 H 表示总角向 Gram、U 为未加角权的逐动能 Gram、c 为角权最大值。令 \(X_j=t_jt_j^\mathsf{T}\)，j 按动能递增。未知子矩阵 \(H_j\ge0\)，满足 \(\sum H_j=H\)，\(H_j\preceq c U_j\)。分部求和后从 \(\mathrm{tr}(HX_1)\) 开始，对 \(\mathrm{tr}(\sum_{j\ge b}H_j)(X_b-X_{b-1})\) 的矩阵内积逐差项取三个上界之最小。第一用 H 支配尾和，第二用 c 倍未加权尾和，第三把尾和改写为 H 减前缀并上包负号的前缀。所需半正定区间支撑函数见 [point](../density_lag_oneouter/nodes.py)。若角权恒为 1，直接使用 U 求和。
* 动能矩中没有的接触支路由 [contact.py](contact.py) 复算。由旧阶加早槽数至多 7，漏在此集合内的只有达 7 时的一次线性漂移，或达 7 时一次三新生腿并在 V 消灭一腿。按实际占据数、四动量、分支掩码保持十点交叉，在 D4 使用未加角权的算子界。程序检查其完整键集和每条支路的原节点积分值。
* 同 n 的两组取三角不等式，不同 n 的二范平方相加。对 \(G\) 列逐控制场选 \(l\in\{4,6,\ldots,24\}\) 和 \(p=2l/(l-2)\)，与 [中心力矩](../density_force_p/center.json) 作 Hölder。[费用函数](../density_lag_sum/account.py) 在合并后调用一次。T 列取 p=4，A 列取 p=2。改进 p 范的确定性计数证明见 [AXIS.md](AXIS.md)。

## 结果与附加比较

[主结果](final.json) 的 budgets.bern 为连续 Bernstein 浮点估值 9.16244308。保留原四范但已采用中心力矩为 9.42301748，旧力矩为 9.76294118。仅 m≤6 的新估值 1.12804249，仅 m≥7 为 8.32027625。两项独立估价相加丢失跨阶合并。程序保留全部分项。

[可选频域诊断](freq.py) 将同一**未经折扣**的九次插值核接入旧酉膨胀证明。[旧频域表](../density_lag_oneouter/timecuts.json) 仅提供正定矩阵候选，频率函数需重新使用
\[
  \int_k^{k+1}e^{(i\omega+\delta)t}L_j(t-k)\,dt,\qquad
  \delta=.004[40.497-(1-.68261479)L_i].
\]
球 Bessel 变换在 \(\omega-i\delta\) 上求值，以六个固定频点的 64 点 Gauss 积分核对。网格与远尾沿用 [膨胀方法](../density_lag_oneouter/) 的导数二阶界与分部积分包络，各格的平方权额外乘 \(\exp(2\delta(k+1))\)。早格的加权 Cauchy 使用同一最大增长。在 [finish.py](finish.py) 中，跨格未知块以两侧已知 Gram 平方根和夹心矩阵的迹范数保护。该方法费用很高，未被选中。仅 m≥7 使用频率估计，其余用 Bernstein，得到 budgets.all 的 9.10046677。频域的改善约 .062，后续算术核验只采用纯 Bernstein。

## 复算

从仓库根运行以下命令。默认使用本目录缓存十点 Gram 和角向控制上端。加 --mini 做小例，加 --algebra 重建角投影计数。

    python -B -X utf8 goal03_dynamic/density_lag_onebern/verify.py --mini --algebra

全链复算请按 [六阶源](../density_lag_onepair/) 和 [角向源](../density_reflect_high/) 的步骤提供 one、five、ang、rh 临时目录。下式的第五个位置是中间格表目录，指定 --full 时会另建临时目录，不改上游。

    python -B -X utf8 goal03_dynamic/density_lag_onebern/verify.py --work ONE FIVE ANG RH BERN --full

仅做连续积分的程序不重新生成物理轨迹。本目录机器结果仍未包含输入、时间离散、压缩、舍入与原始物理证据的误差。
