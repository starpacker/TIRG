# 真实稳态的两种观察与剩余临界问题

原 M1，$a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$，尖球保留频率，零外场。写 $q=\int X$，$\psi=X-q$，$B$ 为零模 Brownian 驱动，$D=1/V$。本目录只作分析和代数核验。连续完整观测用于条件期望，未对相机、确认集或实测时序作新推断。

## 1. 最强结论及边界

令 $\mathcal P=\sigma(\psi_t:t\in\mathbb R)$，$\bar q_t=E[q_t\mid\mathcal P]$。则逐时、逐频和未折扣时钟同时成立
$$
 \begin{aligned}
 \chi &= V\operatorname{Var}(\bar q_0)+\Theta(1),\\
 S_q(\omega)&=S_{\bar q}(\omega)+\Theta\!\left(\frac{D}{1+\omega^2}\right),\\
 D^{-1}\int_0^\infty\operatorname{Cov}(q_t,q_0)dt
 &=D^{-1}\int_0^\infty\operatorname{Cov}(\bar q_t,\bar q_0)dt+\Theta(1).
 \end{aligned}
$$
每个 $\Theta$ 表示上下均有与盒长、质量无关的严格正常数。时滞相关的差在任何时滞都非负。频谱第二行对中心化过程取双边 Fourier 变换。因此若有超热尺度的临界放大，它必须由真实非零模历史可以预测的分量携带。无法预测的分量中既没有发散的时钟，也没有正负长尾抵消后才显得有限的时钟。

与此同时，原零模均匀外场作用于 $[0,T]$，从原稳态出发、初律固定，给定全体非零模在同一时段的记录后，其得分能量保留率
$$
 E\left|E\!\left[(B_T-B_0)/\sqrt T\ \middle|\ \psi_{[0,T]}\right]\right|^2
$$
在每盒 $T\to\infty$ 的上下极限均一致远离 0 和 1。上述结果约束整段记录对外场的灵敏度。单个均值的响应仍可能抵消，$\bar q_t$ 的慢反馈仍可能临界，故没有据此判断 Gate D 通过或否决。

## 2. 阅读顺序

| 要验证的问题 | 证明入口 |
|---|---|
| 观测非零模时，如何同时跟踪零模和它的驱动 | [双通道重建](NONZERO_ZH.md)给出标量反馈方程和首个有号界 |
| 为什么线性与二次通道可以分开 | [热频带下界](THERMAL_GRAM_ZH.md)与[逆矩](GRAM_INVERSE_ZH.md) |
| 如何精确消去三次余项直到真正零频 | [积分因子](NONZERO_DC_ZH.md)式 (6) |
| 如何覆盖任意时间核和任意窄带 | [双边谱界](TRANSFER_ZH.md)式 (2)、(6)、(8) |
| 为什么时滞相关的差非负 | [给定非零模的正关联](ASSOCIATION_ZH.md) |
| 稀疏或密集离散时刻的后验精度 | [任意网格](GRID_ZH.md) |
| 反过来，只给低频或只给零模时 | [真实滤波](FILTER_ZH.md)、[有号创新](INNOVATION_ZH.md)、[严格损失](HIDDEN_LOSS_ZH.md) |
| 只观察零模的时序律能否分清外场和原漂移 | [有序生成元算式](SCALAR_ZH.md)、[固定盒可见下界](VISIBLE_ZH.md) |
| 初始隐藏状态、原噪声和响应时钟的联系 | [低得分](LOW_SCORE_ZH.md)、[全未来初值微分](SMOOTHER_ZH.md)、[初态信息及能量分配](MEMORY_ZH.md) |

## 3. 代数复核

[频带估计](check_filter.py)、[标量对易子](check_scalar.py)、[一次和二次匹配](check_nonzero.py)、[零频积分因子](check_nonzero_dc.py)、[带输入的乘积公式](check_transfer.py)只检查相应代数步骤。最后一个脚本用 512 组有理代入做符号交叉核对。它们不替代文中关于真实测度、极限次序和矩界的证明。
