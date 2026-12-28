# 既有 R3 pilot：绝对 Brownian bridge 误差证书的结构性失败

只读已封存512条（每δ 256）数值电影及实际 preimage noise，无新物理步、无新 RNG、无确认。目标真实冻结统计 T-scale 约2e−5；这里严格否定的是特定 **绝对强误差证书** 的可用精度，并不证明真实数值误差大。

## 1. 每个端点、每一时刻都存在无法消除的 residual floor

采用先前 proposed interpolation，令 t=s/δ∈(0,1)，Z=Wδ，U=W_s−tWδ；条件 preimage ζ=√2∫exp[−q(δ−v)]dW_v。X̃_s=linear endpoint+√2 U，d̃=(y−x−√2 Z)/δ。固定数值 preimages/endpoint 后，任何确定性 drift b(X̃_s) 均不能预测 d̃ 中与 X̃_s 独立的 Gaussian 部分，故 E|R_s|² ≥ Var(d̃|X̃_s,ζ)。这与真实 drift 是否线性/三次无关。

归一化 Brownian 时间 u∈[0,1]、k=qδ。Z 的核为常数1，U 的核为零均值阶跃 1_{u≤t}−t；ζ核（忽略非零尺度）为 e^{ku}。对阶跃 U 投影后，ζ核恰为全局均值 m 加上各区间内部零均值 fluctuation v。于是

Var(Z|ζ,U)=δ ||v||²/(m²+||v||²).

因为 exponential 在 [0,1] 斜率至少 k，任意均匀子区间的方差至少 k²×区间长度²/12（独立双样本 variance identity）。总 within variance ≥k²[t³+(1−t)³]/12≥k²/48。分母 ≤||e^{ku}||²≤e^{2k}。故每维、所有 t、任意 endpoint/noise 的严格解析 lower：

**Var(d̃|X̃_s,ζ) ≥ q² δ exp(−2qδ)/24.**

真实 Fourier conjugate 约定一正/负复对对应2个正交 real coords，所以全 signed modes 求和就是 full real trace。即使给出更强的精确 Gaussian 积分，旧 ledger 中的 ∫ E||R||² 也不能小于这个量。将这一 positive residual lower 代入旧 contraction energy upper expression 只能说该 **上界表达式的数值必然很大**，绝非实际物理误差的下界。最宽松的 detector covariance max 作为 whitening 分母、四个非零时刻，且假设初始误差0，得到：

| δ | full123 mode floor | 仅相机6维假想 floor | full 绝对 detector fee 的最小值 | 假想直接 camera fee 最小值 |
|---|---:|---:|---:|---:|
|.001|15.70739|.22026225|23.9499|2.83610|
|.0005|8.42270|.11483352|17.5379|2.04779|

最后一列甚至不主张真实 camera subspace 本身 contractive，仅是对更理想投影方案的乐观诊断。实际 bounded score difference≤2 截断后仍只有 trivial。离目标 2e−5 约6个数量级。

## 2. 全部现有 endpoints/noise 的条件均值诊断

每个 substep、三点 GL（仅名义积分，无严格 quadrature remainder），Gaussian conditional mean m̃、d̄ exact analytic，E b = b(m̃)−u Σ Var(X̃_k)m̃/2 + gΣ K Var(X̃_k) e0。计算 actual full cubic drift（数学只读）和 residual mean square，结合精确 Gaussian conditional noise floor（未包含 b 的 nonlinear remaining variance）。所有128 raw group SHA verified。

|δ|全 mode 条件均值残差²|相机均值残差²|精确形式 GL3 noise floor|均值+noise absolute fee 名义值|
|---|---:|---:|---:|---:|
|.001|70.1864|.933873|36.1313|62.3095|
|.0005|35.6254|.467864|18.0696|44.2811|

因此没有必要花成本评估所有 cubic drift 的 Wick6，因为已经证明在该 absolute contraction scheme 下，即使最佳 predictor 仍有 irreducible bridge noise，绝对费无法闭合。

## 3. 只读 signed MLMC 替代路线（未认证）

同 normal 的 fine−coarse signed difference 从现有 SCORE NPZ 直接算；按照 primary two independent antithetic group means 计算 pooled conditional variance。Direct score 差的方差 6.630e−10/9.983e−10，比各自 fine direct 方差8.046e−4/9.506e−4小约10⁶倍。Partial 差方差5.909e−9/1.131e−8；full 差 5.548e−8/5.972e−8，因 full stationarity correction 噪声更高。Direct delta means root1131 +4.448±5.594µ、1132 −4.250±3.488µ (T-scale)，是真实 paired numerical filter 的名义 weak difference，与 absolute floor 的巨大值非矛盾。若假设二阶弱渐近和相同起点/真正 stationary πδ（未证），Richardson (4fine−coarse)/3 的 full nominal root1131 +13.409±31.322µ、root1132 −4.768±53.584µ，仍异号未分辨，不能用以宣称总体通过。Direct/partial 也保留全部值与 chain SE。已有两 δ 不足以支付 rigorous weak remainder、实际 stationary bias 或 full movie KL upper。

结论：不推荐继续绝对 bridge remainder 路径；应利用实际有号局部 weak defect 与已有 coarse/fine common-noise cancellation，避免 detector whitening 放大微观 Brownian bridge 中与可观测物理无关的 residual。无需新物理也能确认当前证书形式的 structural failure；没有新的观测结论，Gate D仍未通过。
