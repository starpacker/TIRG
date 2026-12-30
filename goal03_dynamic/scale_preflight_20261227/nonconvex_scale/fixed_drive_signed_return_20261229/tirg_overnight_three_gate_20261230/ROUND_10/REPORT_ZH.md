# 夜间并行轮 10：真实稀有窗共享 Fisher 预算与所有 R 的 B 混合 curl 物理系数

**Gate D OPEN。** 原真实连续 M1 固定驱动，无新增物理积分、无 confirmation。第一关不再只写条件判据：将真实稀有窗数值认证推进到更深负质量；第二/三关将既有 R3 真短时 B 系数直接拓展到原全部 cutoff 物理尺度，明确其可以给出的实际指数方向与仍欠的 finite-frame 传播。

## Gate 1：把共享 Fisher trace 预算转移到 polynomial-rare 真实时间窗

早先 ed69d443 的共享 Fisher trace 只在正质量 regular slow slice 得证；不能自动用于 f62f4ce 的多项式稀有低 J0 窗。此处支付该缺口，沿原 a27605f POWER_ZH 与 AUDIT_DEEP_ZH 两重极限。选择相邻概率比阈值如上游，w=ζ² 为光滑截断，Ew≥V^-p，支撑概率/Ew≤V^(1/3)。加权 path law relative original KL≤log(1/Ew)=O(log V)，从原窗口前至少固定 L+1 时间至 T。Föllmer drift（可先有限能量停止）给实际额外适应 drift u 的平均能量 ∫E_w||u||²≤4 log(1/Ew)/V；初态 KL 非负已包含在 chain rule。边缘密度 ρ_t^w 的 Fokker–Planck drift 是 b+E_w[u|X_t]。以 H_t=∫ρ_t^w logρ_t^w，真实 entropy balance 给
```
H_T−H_0 = ∫[-E_w div b − V^-1 E_w||s_t^w||² + E_w<ubar,s_t^w>]dt .
```
用 δ Young，extra cross ≤δ/V ∫I + (V/(4δ))∫E_w||u||²；除 VT 后后一项 o_V(1) for fixed δ,T。真实上游单位窗 path good bound Q,Z,b²（坏域任意逆幂概率与多项式矩、w/Ew 至多 V^p）给加权局部 E||b||² 和坐标 Z 一致。H_T 的 Gaussian second-moment lower 为 (N/2)log V−C V。H_0 的 upper 不用未付的 rare log-density tail：从 −1 至0 同初态法、与纯 Brownian path 对比，KL ≤V/4 ∫E_w||b+u||²≤C V；Brownian terminal marginal density sup ≤(V/(4π))^(N/2)，故 H_0≤(N/2)log V+C V。常数不依 T，原固定单位窗 bounds 与 polynomial rare weight 支撑。熵平衡可用 finite-R 平滑/有限能量近似和 lower semicontinuity，Young 保证 finite integrated Fisher。真实 div b=−9 TrK−N(τ+Z/6)。先 V→∞、T→∞、δ→0，得到
```
(1/V²) avg E_w ||s_t^w||² <= 9 n2+n Λ+o(1).
```
没有假定此稀有窗自己平稳。

还需确保与原 per-mode score caps 用同一个得分。原 POWER 的适应端点 shift e_i/√V 对 w test 作 IBP，直接得真实时刻倾斜 marginal
 −s^w_i(X_t)/sqrt V = E_w[S_i(t)−partial_i^path w/w | X_t]。
取 w=ζ²，则 sum (partial w)²/w≤4 sum (partial ζ)²≤C/V×1_support（沿用原 path derivative estimate）。除 V 后加权归一、相邻支撑比 V^(1/3) 仍 o(1)。Conditional Jensen、真实平方鞅预算和时间移窗给同一 s^w 的径向层 per-mode budget c(h) 原式 (6)。因此可以在各层取实际 time-averaged normalized Fisher i(h)，共同满足 i(h)≤c(h)，共享迹 budget；用 β=min(M,1/i) 放入原真正 marginal score IBP。每层正余弦同权，所有测试 eta、ψ²−z、qη 的原 j,b 关系仍成立，且 norm≤trace 如原证明。固定有界 β 先取原几何和两重极限，再 M→∞（真实 X,g 上界控制极限）。凸对偶
 sum w/i /V ≥ sum min_{0<x≤c}(w/x+λ x)/V−λ(9n2+nΛ)
可用于 j(w=1) 和 b_*(w=κ²)，二者实际使用相同 reciprocal score。未把 steady slow-slice trace 直接套 rare window。

### 新有理证书
原 J0 窗 constraints X≤6(t+D)−p/4，z≤6(t+D)+3p/4，Λ≤D+p/8。使用上述 shared trace dual、1024整数胞、λ_j=.014、λ_g=.013、所有新 cap/outward 算术。本轮另精化 AUDIT_DEEP 中 .016 项：先对 U=E q² A 优化 36a√(Ur)−U≤324a²r，再对 r 优化 9a√(Yr)−(162−324a²)r≤a²Y/[8(1−2a²)]<.0151Y。仍用原 EPS 及其他保守边界。代码 `certify_J0_trace.js`；保留失败值。
在 D=.00005 时 t=.2221,.2222,.2224,.2226 均严格通过，最深 .2226 共1028 boxes 正最小 gap≥.00004555；.2228、.223、.224… .234 未闭合。故真正 original J0 polynomial rare low-window bound 可推进至 τ≥−.2226（选严格内点 d=.000025），优于 f62f4ce 的 −.2221。仍距离最深 −.234；此为严格实际局部恢复证书，**不是临界排除**。该改进虽数值有限，但真实 rare 共享 Fisher 证明可复用于其他物理约束，避免重复松散独立 trace。

## Gate 2：全 R 原固定驱动 B 真实三帧混合 curl 係数

令 physical s=R² t_engineering, V=R³, noise D=1/V, a=.18sqrt3 fixed, e_i,e_j,e_c 是原 cosine B modes i=(1,0,0), j=(−1,−1,0), c=i−j=(2,1,0), d=i+j。S_c=E ψ_c²。7e4533ba4 的原真实 mixed three-frame contrast Δ(h) 在 physical lag h 的 exact stationary IBP:
```
lim_(h→0) Δ_h/h²=2D E[ψ_c(∂_j b_i−∂_i b_j)]
=2 sqrt(2) a S_c/(V R²) >0 .
```
因为 κ_j²−κ_i²=1/R²、e_i e_j=(e_c+e_d)/sqrt2，translation E ψ_c ψ_d=0。此式适用于所有原真实 finite R retaining这些模，不是 R3 弱 a 或独立校准物理模型。Actual score Cramer-Rao I_c/V≤25 eventual ⇒ S_c≥1/(25V)，所以 coefficient≥2sqrt2 a/(25V² R²) 严格。Detector 原同三不同模 cubic expectation 不变。

实际 frozen engineering h0=.004 对应 physical h_R=R² h0。精确 finite-lag forward representation
 M(t,s)=<b_i^*,P_t(ψ_c P_s b_j)>−swap
为混合导数，M(0,0) 上述正数。由 actual norm：
```
|M(t,s)−M0| <= Σ_(i,j swapped) ||b_i^*||_2 (
  ||P_t(ψ_c b_j)−ψ_c b_j||_2
 + ||ψ_c (P_s b_j−b_j)||_2).
```
其中第一项可用真实 forward stationary variogram Jensen，第二项可用 Holder+真实 b_j variogram interpolation（或 s||L b_j||_p）。∥b_i*∥²=∥b_i∥²−4DΛ_i+4D² I_i，原 score 上界已知。不对 reverse score 施加未知 L² generator。若上式在整个 t,s∈[0,h_R] 有 <M0 的 uniform bound，真实 Δ_h≥h_R²(M0−error) ⇒ 输入原三帧 noisy moment lower。实际关键 propagated relative residual 尚未支付；不能只看正 Taylor 系数判 frozen lag。

## Gate 3：此 protected mixed coefficient 的候选幂与真实物理时钟

若同一真实临界族 S_i,S_j,S_c∼R^(-1−η_stat)，则原物理 h_R=R² h0 的**形式 leading normalized three-leg contrast** h_R² M0/(sqrt(S_i S_j S_c)) ∼R^(-(1−η_stat)/2)。这是直接 active curl/noise/physical geometry 算出，而不是先指定 ω_J。若并且证明整个真实 propagated residual 相对 M0 严格受控（以及 raw detector conversion √R 固定噪声、真实 standardized moments），则 B 原 cubic Gaussian readout KL 下界为 c R^(-(1+2η_stat))，即 θ_B≤1+2η_stat。条件仅标清方向；没有声称真实 θ_B equality 或 Jp。若实际物理 z≠2，h_R/Tcorr 变化，正是必须支付的 propagated term；不能令 h_R→0（它在物理单位增长）。共同 bare J² 竞争仍需另证 renormalized decay，A/B 排序和 Gate D 都未通过。