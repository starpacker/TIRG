# 从单部电影的奇矩到判错成本

取原五帧观测的正序律 P 与倒序律 $Q=\Theta_\# P$，正反先验各半。只在本页取 N 部**独立同律**电影，方向标签在所有电影中相同。允许的误判率是冻结的 .2。这里证明的是在给定模型参数下能达到的判错率，不计拟合未知模型的训练成本。

## 用一项方向奇统计量就能保证的最优检验

设 $M=(P+Q)/2,\ x=d(P-Q)/(2dM)$，故 $1\pm x$ 是两方向相对 M 的密度。若 $O\circ\Theta=-O$，且 $E_P O\ge a>0,\ E_P O^2\le b$，则
$$
 m=E_M x^2\ge m_0=a^2/b .
$$
因为 $E_P O=E_M xO$。只观察每部电影的这个 O，推到标量轴后重复同一证明也成立，故下述**充分数目**对标量推前律的最优似然检验就已适用。其规则是将每部 O 在两个方向下的对数似然比求和，正值判正序，零值随机平局。相机完整似然的最优风险只会更低。

对奇数 N，$\alpha=N m_0/(1-m_0)\le1$ 时有
$$
                 R_N\le (1-m_0)^N/2 . \tag{1}
$$
此上端在只给定后验二矩时可达。抽象实验以概率 $m_0$ 精确揭示方向，余下概率给两方向同一个符号，仅全擦除才要猜。这个取等例子不满足原含噪电影的全支撑性质。实际相机无需有这个结构。

[完整推导与独立复核](../risk_check/PROOF.md)先用独立擦除将 m 减到 $m_0$，把 $2R_N$ 写成标准 Cauchy 频率下
$\lambda(s)^N$ 的平均，其中 $\lambda=E_M[\sqrt{1-x^2}\cos(s\operatorname{atanh}x)]$。负值处奇次仍有指数上包。将 $x^2 dM/m_0$ 作为新概率，用 Jensen 将混合问题减到一个幅值。Cauchy 频率绕圆后的积分转成均匀角平均 $E\exp[-\alpha/(1+\sqrt{1-x^2}\cos\theta)]$。当 $\alpha\le1$，函数 $\exp(-\alpha/u)$ 在 1 的切线控制所有非负 u。取平均后消去指数补偿。复核进一步证明，所有奇数共用的最大适用范围是 $\alpha\le1.53639711358\ldots$。对本案三个充分数目均只需较简短的 $\alpha\le1$。偶数可丢弃一部后用奇数结果。

作为已知背景，[对称信道的 Bhattacharyya 参数与判错关系](https://engineering.purdue.edu/~chihw/pub_pdf/04C_ISITA.pdf)及本仓库[固定亲和度的奇数极小风险](../../research164/proof.md)分别讨论单次参数和另一个极值方向。本页以可测奇矩下端限制最大风险。这里没有完成文献优先权判定。

## 只需已证均值、二矩的可执行检验

给定 N 个读数，取
$$
 c=\frac{a}{\sqrt{b(b-a^2)}},\qquad S=\sum_{i=1}^N\operatorname{asinh}(cO_i).
$$
以概率 $(1+e^{-2S})^{-1}$ 判正序。此概率是决策规则，并无后验解释。由反演对称性两个方向的误判率相同。正序错误至多为
$$
 \tfrac12 E_P e^{-S}=
 \tfrac12\big[E_P(\sqrt{1+c^2 O^2}-c O)\big]^N
 \le \tfrac12(\sqrt{1+c^2 b}-ca)^N
 =\tfrac12(1-m_0)^{N/2}.
$$
因此无需知道标量似然就有另一套保证。用 [test_statistic.py](test_statistic.py) 中 observed 接收按原增益还原的五帧三复数，按第一壳、第二壳、第五壳排序。B 的三腿动量之和为零。把每部电影的标量传入 forward_probability。输出是选择正序的概率，判错证明使用精确实数，代码的数值例子只作代数核对。

* 离散启动 A 取[首末第一腿功率分别截到 6 后作差](../../goal03r4_next/a_lower/layer/PROOF.md)。其稳态均值恒为零。
* 离散启动 B 取[原有理权](../../goal03r3/weakdual/spectrum/reverse.py)及[四边三腿实部平均后截到 ±.48](../../goal03r4_next/b_lower/PROOF.md)。两项用[更正后的五阶段输入](../../goal03r4_next/fifth_bounds.json)，与[上轮证书](../../goal03_final/certificate.json)逐字段相同。
* 连续稳态 B 用[连续三角权](../edge_review/PROOF.md)，不截幅，均值和二矩见[复核](../b_review/REVIEW.md)。没有把 KL 下端反推成奇矩下端。

## 必要数目及两项联合约束

设亲和度 $\rho=E_M\sqrt{1-x^2}$，对称性使 Chernoff 信息为 $-\log\rho$，由 Jensen 及 $m_0$ 得下端 $-\log(1-m_0)/2$。对 KL 上端 I，沿[奇数二元极值](../../research166/proof.md)，令 $u\log((1+u)/(1-u))=I$，有 $\rho\ge\sqrt{1-u^2}$。这给 Chernoff 上端。对奇数 N，[164 的下包](../../research164/proof.md)说明最优判错至少为
$$
 \Pr\{\mathrm{Bin}(N,(1-u)/2)>N/2\} .
$$
逐步加观测保证真实最优风险不增，因此排除一个奇数也排除其下所有数。对照的下一个奇数仅是二元比较实验的风险。

离散启动还有同一电影的 Jensen–Shannon 散度上端 J。写 $t=x^2$，$d(t)=1-\sqrt{1-t}$。$I/4,J$ 对应的积分函数分别为
$$
 i(t)=\tfrac12\sqrt t\operatorname{atanh}\sqrt t,\qquad
 j(t)=2i(t)+\tfrac12\log(1-t).
$$
任取 $a_1,b_1\ge0$ 使 $a_1 i+b_1 j-d\ge0$，则 $1-\rho\le a_1 I/4+b_1 J$。可用该值代替单独 KL 给出的亲和亏损。第 k 次项的系数为
$$
 \frac{a_1+b_1/k-2\binom{2k}k/4^k}{4k-2}.
$$
中心二项比递减。[restarts.py](restarts.py) 逐相机验证第 42 项起的尾项全非负，前 41 项除 t 后在单位区间转成 Bernstein 基并二分。参数及分区数随[回执](restarts.json)保存。[另一套程序](check.py)改在 38 项处截断并在闭区间用实根隔离，后续系数仍非负。初试只保留 19 项时不能覆盖两组参数。对每个最终阈值另用二项整数和、定点幂、对数正项级数复核。在取得上界前未对临界位置、关联时间或驱动做拟合。
