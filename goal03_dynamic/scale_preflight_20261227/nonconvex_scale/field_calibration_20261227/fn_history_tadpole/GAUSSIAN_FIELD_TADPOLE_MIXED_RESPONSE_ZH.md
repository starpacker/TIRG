# 原未补偿 J 的 field tadpole：固定 .004 两顶点真实 Gaussian 系数

数学-only，r=1、原 Fourier sharp Galerkin 模式与 b=(1,1,0),c=(1,2,0)，h=1/250。沿用既有 `bc_gaussian_low_triad_support.py` exact rational Wick stationary+semigroup fixture；唯一修改原 vertex convolution 加独立 D2 coefficient −ε/2，J 强度 j，λ ratio=0。VJ°=2PφΔφ−ΓVJ 和 D2°=−P(φ²−σ²)/2，后者 genuine gradient of −∫φ³/6+σ²X0/2。均为 Gaussian Wick normal ordered。没有 sampling 或 tuning。

极化：[jε]F=F2(VJ°+D2°)−F2(VJ°)−F2(D2°)。纯 D2 是 reversible gradient tangent，F2(D2)=0 精确（fixture interval 含0，高精度值~10^-83）。各 cell 使用相同 exact rational Wick sums、exp alternating Taylor degree60 rigorous intervals，outer rational rounding 10^-12。全部 R3 full123、R4 full257 与各自 restricted7/9 的 `out` 全字段逐字节数学值相同（包括三项 μ2,μ1,μ0、curvature、interval）。支持 theorem：两个 quadratic vertices 与四 external roots 的 connected graph 是 tree；每 bridge charge 由固定外腿 subset sums 确定，只能 0,±b,±c,±(c−b),±(c+b)，后者在R3不存在。纯 power disconnected parts stationarity cancel。故 fixed r 与 fixed camera 时间下，对所有更大 R（包含这些 mode）该 mixed coefficient invariant；并不是随 high mode count 变化。

|R|mixed [jε]F_h (nominal high precision)|strict rational interval|mixed F''(0) exact|
|---|---:|---:|---:|
|3|−1.3379946710063586516e−6|[−1.337995e−6,−1.337993e−6]|54/2185|
|4|−1.4486828740193127603e−6|[−1.448683e−6,−1.448681e−6]|3456/128915|

注意短时 curvature positive 与固定 h arrow negative 共存；不要用 curvature 符号替代传播。

原 H=0 Gaussian tadpole ΓVJ,0=−2Σ K_k/(K_k+1)，R3 exact −4428072852264/18631619545≈−237.66440923555；R4 −14435793634875739401348/28684295803631993525≈−503.26470392374。依 root field-shift Ward，原未补偿与 Wick field anchor 的 j²u correction 包含这一数乘 [jε]F_h/r；r=1，故此项严格 positive，区间 R3 约 [.000317993315,.000317993792]，R4 约 [.000729070014,.000729071022]（准确按上述两个 rational 区间端点相乘，另见 exact ledger JSON）。由于 ΓVJ,0=−2N_R+O(R) (Σs=O(R)), 该独立 field term O(R³) 且 leading 非零。它与 previous normal-ordered connected O(R) 是不同项；mass tadpole 与其他 compensation terms 仍需完整 ledger，不能从此单项宣称原 physical total、actual u=1 或 critical Jp 领先。无 Gate D。
