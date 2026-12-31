# 固定驱动下真实稳态的抵消与移动临界点

**判定尚未完成。** 对原三维 M1，$a=.18\sqrt3$，零外场，尖球物理截止，$V=R^3,\ \beta=-\tau,\ D=1/V$。这里谈的是围绕真稳态均值的涨落。已有[近零排除区间](../moving/JOINT_WINDOW_ZH.md)为 $0\le\beta\le1/800$。本轮多数结果覆盖 $0\le\beta\le.234$，包括 $.15625,.234$，但这一覆盖范围只属于下述分解、上下界和必要条件。**两个深负质量点的存在与排除均未证明，Gate D 未通过。** 未增加物理积分、读取确认集或启动 Phase 04。

## 建议先复核的四项

1. **只看一次删去指定坐标的快照。** [零模](SNAPSHOT_ZH.md)和[全部非零实 Fourier 模](ALL_MODES_ZH.md)分别给出同一个双向判据。对足够短的固定物理时长 $h$，
   $$
   V\operatorname{Var}_\mu u\asymp_h 1+V\operatorname{Var}_\mu\mathcal B_{e,h}(Y).
   $$
   $Y$ 删除被测的一个实坐标。只在求函数值时把被删坐标从锚点启动，随后使用原全场半群。输入快照服从真稳态边缘。完全不预设时间标度。若只看真实时序，任意固定时长的指数加权力也有同样的双向关系。
2. **按频率分开热噪声和有号反馈。** [连通谱式 (2)–(5)](CONNECTED_ZH.md)只要真实三、四阶关联。任一频带 $I$ 中，目标谱 $M$ 与带相位的连通交叉谱 $\mathcal C$ 满足
   $$
   |M-\mathcal C|(I)\le\sqrt{M(I)\mathcal H(I)} ,
   $$
   其中 $\mathcal H$ 是由真二矩决定的直接热项。即使力和热噪声完全相关，这个误差界也成立。超过热尺度且比例持续增大的峰，必须由有号连通项重现。[完全去掉零模的谱版本](SPECTRUM_ZH.md)列出额外假设。
3. **给出全部非零模的过去与未来。** [双边谱](../new_invariant/TRANSFER_ZH.md)与[条件正关联](../new_invariant/ASSOCIATION_ZH.md)证明零模不可预测部分的相关函数每个时滞都非负，功率谱每一点均在 $cD/(1+\omega^2)$ 和 $CD/(1+\omega^2)$ 之间。零频也成立。可预测分量的慢峰仍可能存在。这一结果使用完整场历史，不能转作相机性能声明。
4. **容许随全场变化的低频振幅。** [主线 R160](https://github.com/starpacker/TIRG/blob/be594f1c3f3cc8ab381c707b209c2eda882686fb/final_20261231/ROUND_160_TRUE_DEEP_DETERMINISTIC_SCHUR/REPORT.md)给出状态无关低频输入的有号界。[本轮扩展](ADAPTIVE_ZH.md)对一个 $|\xi|\le.1$ 的复平面波允许任意状态依赖振幅，同时保留 $|p|\ge.93$ 的全部真实响应。此投影演化一致衰减。若零模易感度发散，全梯度的时间积分能量必有固定正比例落入 $0<|p|<.93$。这里的频带划分是证明工具，物理模型没变。

## 证明依赖与其他入口

| 问题 | 证明及限制 |
|---|---|
| 零模能否自己失稳 | [全局割线与真实重建](../new_normal/SECANT_ZH.md)用非零模的两条标量记录把零模均方误差压到 $O(D)$。[信息量](../new_normal/POSTERIOR_ZH.md)给出相反方向的热宽度下界。 |
| 哪种共同波动不可少 | [混合累积量](../new_normal/MIXED_ZH.md)给无权等时下界。[慢化下的符号与重建](TRANSFER_ZH.md)保留真均值附近两侧的选择。 |
| 第一壳及所有非零波数 | [慢窗符号](../new_normal/SHELL_SIGNED_ZH.md)、[去掉一对模式的热下界](../new_normal/ALL_SHELL_ZH.md)、[各相位联合消元](../new_normal/PAIR_ZH.md)。最后一步不需标准化极限不塌缩。 |
| 保留多少次非线性反馈 | [参考系数](../new_normal/WICK_RETURN_ZH.md)、[完整一至三次回传](../new_normal/WICK_THREE_ZH.md)、[等时四五次余项](../new_normal/WICK_STATIC_ZH.md)、[尖球第一壳](../new_normal/WICK_SHELL_ZH.md)。余项始终在真稳态下计算，第一壳有边界损失。 |
| 单个噪声通道如何改变宏观涨落 | [单通道置换](ONE_NOISE_ZH.md)精确恢复易感度。[真实后验平方](POSTERIOR_ZH.md)保留主动曲率配对。[无限体积扰动](INFINITE_ZH.md)只在列明的慢化及全场放大条件下成立，尖球边界未补齐。 |
| 空间选位能否抵消热激发 | [占有估计](OCCUPATION_ZH.md)、[双场割线](PAIR_ZH.md)、[同一条被选路径](SAME_PATH_ZH.md)。无权空间平均有正余量，依场选择的空间权仍可能避开它。 |
| 真实路径上的联合费用 | [有号变分](../new_hypo/SIGNED_PATH_ZH.md)、[局部逃逸](../new_hypo/LOCAL_ESCAPE_ZH.md)、[热平衡约束](../new_hypo/THERMAL_BALANCE_ZH.md)、[方向粗糙度](../new_hypo/ROUGHNESS_ZH.md)、[外壳必要性](../new_hypo/DOUBLE_NOISE_ZH.md)。 |
| 转移中的确切热损耗 | [径向公式](../new_hypo/RADIAL_ZH.md)、[方向控制](../new_hypo/STEERING_ZH.md)、[全局重置](../new_hypo/RESET_ZH.md)、[主动张量](../new_hypo/ACTIVE_TENSOR_ZH.md)、[单位损耗](../new_hypo/UNIT_COST_ZH.md)、[起点检查](../new_hypo/START_COST_ZH.md)。严格损耗尚不能抵过全部负质量增益。 |
| 驱动信息、条件时钟与观测 | [完整索引](../new_invariant/INDEX_ZH.md)，含真实零频、反向观测与条件密度的证明。 |

## 怎样读最终缺口

令 $q=\int X$，$\psi=X-q$，$\mathcal P$ 表示非零模全部时间历史。当前已得
$$
 \chi_q=V\operatorname{Var}(E[q\mid\mathcal P])+\Theta(1)
        \asymp_h 1+V\operatorname{Var}\mathcal B_h(\psi).
$$
噪声无法独自制造发散，也不能在超热峰中遮住同量级的净反馈。关键在于原方程产生的非零模之间能否共同维持足够强的正反馈。删一个坐标后剩余场仍可携带同一个集体变量，逐坐标套用上界不能消掉它。判定零模需要独立控制右端快照方差能否超过 $1/V$ 的量级。若要认定连续移动临界点，还须分辨相共存与连续慢化并核对长波标度。这里没有把单一零模发散当作整个 Gate D 的充分条件。

## 复核

从本目录的上一级运行下列命令。脚本共 14 个，只复查有理界、符号代数和格点恒等式。它们不验证热力学极限，也没有对微观场作物理积分。

```sh
set -e
for script in stationary/check_*.py new_hypo/check_*.py new_invariant/check_*.py new_normal/check_*.py
do
    python3 -B "$script"
done
```
