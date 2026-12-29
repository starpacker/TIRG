# D-B08 独立重复谱率卷积 oracle

**状态：VERIFIED（独立 scalar oracle 与 fixtures）；BLOCKED（实际中心）。** 本项不是 Agent3 主证明，未产生新的实际中心，未新增任何物理采样。已读不可变基准 6306f2edaeede4d6fa217232fdee5057945942ab 的 TIRG_Phase03_Agent3_Propagation/path/propagation.md，blob 2d34f1259724e7aec694bd7cf6de5557f30a68e4。原真实 R3、r=u=1、H=0、h=1/250、N=33,d≤15；比较 OU q_k=K_k+5/2。此 oracle 只定价普通标量时间核，不代替同阶重求和的矩阵指数。

## 证明

按时间卷积，d+1 个非负延迟 t_i、总和 h。令 Λ=max λ_i, a_i=Λ−λ_i≥0。对单纯形积分 exp(−Λh) exp(Σ a_i t_i)。所有展开项非负，可以逐项积分；Dirichlet 单纯形积分 Σt_i=h 上 ∫∏t_i^{j_i}=h^{d+Σj_i}∏j_i!/(d+Σj_i)!。因此

K=e^(−Λh) h^d ∑_{m≥0} h^m H_m(a)/(m+d)!,

其中 H_m 为 complete homogeneous polynomial。程序直接用无减法、ascending recurrence H[j]←H[j]+h a_i H[j−1]，初始 [1,0,...]，精确等于逐个乘 (1−h a_i z)^−1 的截断。对 m≥M+1，H_m(a)≤binom(m+d,d) (max a)^m，故除去 e^(−Λh)h^d/d! 的尾≤x^(M+1)/(M+1)!/(1−x/(M+2))，x=h(max a)。在 N=33、单腿率≤167/2 的范围内 x≤5511/500=11.022。M=64 时**严格有理数上界 8.127391481592404e−24**，小于 board 的8.2e−24。

公共指数用独立正 Taylor 级数 exp(t) 的有理下界与几何尾上界后取倒数；E=96。最终所有区间含确切值，代码中不使用普通 float。源 amplitude 可为整数、有限十进制字符串、有理字符串，或上述二元区间；浮点 JSON 数字拒收。所有相同 sorted rate multiset 的有号 amplitudes 先合并再定价；对负值和跨零区间取四端点乘积 min/max。额外单列 midpoint amplitude kernel interval 与 amplitude rounding halfwidth upper，避免把系数不确定性混成时间传播尾。输入区间之间未知相关性安全按独立 worst-case 包围；若有精确 cancellation，直接 rational sum 无损。单个正核不蕴含有号聚合正。

## 独立测试

python test.py：9 组 fixture PASS，包括 d=0,1,2,15 全重复率；两 distinct elementary divided difference；双低高率 elementary 卷积 (重复率无需除零)；60 种相同 multiset permutations 完全相同；相距 10^-60 两率不丢精度，核区间宽度严格 <10^-90，与使用 220 阶独立指数计算的 elementary divided difference 区间相交；±10^30 跨 permutation amplitude 先相消后保留 -1，结果严格负。尾部断言用 rational 而非打印值。TEST.json 中 decimal 是外向显示（极小核显示0到1e−32，不表示内部宽度）；精确 CLI 保存完整分数字符串。FIXTURE_LEDGER.json 另示范带 amplitude 区间的合并，对应 FIXTURE_RESULT.json。

运行：
  python test.py
  python oracle.py FIXTURE_LEDGER.json
  python oracle.py actual_ordinary_ledger.json

实际 ledger schema:
  {"h":"1/250","rows":[{"rates":["47.5","52.5"],"amplitude":"-7/101"},...]}
这里 amplitude 已包含所需的所有有号静态/多项式或目标泛函系数。对于 H0/H1/H2 的向量或 Wick 字账本，需按相同输出目标及 j 分组，不能把不同多项式字/score factors 合成一个 scalar amplitude；可分别调用 kernel() 或 interval_sum()。现无对应 actual emitted ordinary ledger/manifest，故不虚构数值。已在本地工作根查找并读取基准 proof：基准明确声明中心尚未给出，不将既有另一 projection 的 1.3155e−4 当中心。

| 误差栏 | 当前 |
|---|---|
| scalar kernel arithmetic | VERIFIED 正级数与 exact rational 夹逼；实际有号 amplitude 加权总误差须 ledger |
| 同一个 ordinary d≤15,N=33 propagation tail | 基准严格 ≤6.1e−8（不是 scalar coefficient 误差） |
| actual static/score transfer | BLOCKED：同一行 H_j、trial v,u,w 与 γJ、σJ/M/N/b 及相应 ε₀ 尚未获得；基准给公式，不是已支付中心 |

首个缺少 artifact：**Agent3 同 ordinary (15,33) 路径生成器输出，携带原始 signed path coefficients（含 Wick output 字或已验证静态泛函权重）、sorted rate tuple、j、F/G branch/sign、完整 manifest / projection id**。若实际使用 same-degree-resummed (15,19)，本 oracle 仅用于独立小标量块/测试，不套 6.1e−8 或其矩阵指数。待该 artifact 到达，可定价 scalar arithmetic；仍需 Agent3 按原行同时支付静态/score transfer，方可排除 f(h)=0。未开启确认、模拟或新观察。

