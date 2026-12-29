# D-B08 · 独立重复谱率卷积 oracle（P0，短任务）

**定位：** Agent3 已认领实际 A finite center。此项不另起一套全中心，而提供独立、可合作的标量时间 kernel oracle，避免重复率/近重合率的高阶数值减消。基准 [6306f2e path/propagation.md](https://github.com/starpacker/TIRG/blob/6306f2edaeede4d6fa217232fdee5057945942ab/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_Agent3_Propagation/path/propagation.md) §1/5，ordinary row d≤15, N=33, h=1/250（严格传播尾≤6.1e−8）。若 Agent3 选择 same-degree-resummed (15,19) row，该 oracle 仅作独立 fallback/小块 test，不能套其矩阵指数。

对普通一条 scalar path rates λ₀,…,λ_d，取 Λ=max λ_i, a_i=Λ−λ_i。正时间卷积精确
    invLaplace[∏(z+λ_i)^−1](h)
       = e^(−Λh) h^d Σ_{m≥0} h^m H_m(a)/(m+d)!,
H_m 为 complete homogeneous polynomial，生成 ∏(1−a_i t)^−1。积分单纯形正幂级数即可证明；无需 distinct-rate，重复率直接成立。H_m 用 ascending convolution recurrence exact rational。m=M 后（除去 e^(−Λh) h^d/d!）尾≤(h max a_i)^(M+1)/(M+1)!/[1−h max a_i/(M+2)]；本行 rate envelope≤(167/2)×33，h max a≤11.022，M=64 时该归一化尾小于 8.2×10^-24。common exponential 向外定价。

## 验收

- 独立 standalone rational/outward-rounded oracle 和 fixtures：所有 rates coincident、两 distinct rates 与 elementary integral、任意 permuted rates identical、近重合 rates 不失精度；
- 对实际 emitted ordinary rate-path ledger（如 Agent3 已提供），先把 signed amplitudes 按 sorted rate multiset 合并再乘 kernel，给 amplitude-weighted 整体 scalar interval；单个 kernel 是正的，不表示 signed sum 正。
- 将 scalar coefficient rounding、原匹配 propagation tail、actual static/score transfer 三栏分开。旧浮点 1.3155e−4 来自不同 projection，不可用于中心。只有同一匹配整体 f(h) interval 真排零，才可报告主证明非零（由 Agent3 整合）。
- 若 ledger 尚未提供或主导误差在 actual static transfer，返回可执行 oracle 与首个确切缺失 artifact/误差规模，停止。不要另起巨大中心 graph，不跑新 physical。

独立核对资料：de Boor, Divided Differences, https://arxiv.org/abs/math/0502036（Opitz/矩阵指数形式可作交叉检查）。
