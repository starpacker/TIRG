# 夜间并行轮 08：整个真实隐藏未来的信息容量、临界早时钟下限与原帧距可积电流证书

**Gate D OPEN。** 原真实固定驱动 M1；不新增物理积分，不开 confirmation，不更换原模式/相机。此轮将“有限局域探头”的容量上界推进到**任意长的整个隐藏未来路径**（随 χ 增长，非 O(1)）；其与精确非线性解码相结合，推导真实慢临界候选对早时钟的可证约束。第三条为数学上严谨的原帧距 sufficient lower test，不假设时序半群近似为 Gaussian。

## Gate 1：实际整个 hidden future 对初始 soft 坐标的统一分辨率上界

取原单位实 Fourier mode e（q 时 e=e0），F=<X,e>−E<X,e>、S=E F²、χ=VS。定义 H_{[0,T]} 为 true trajectory 中 e 的所有正交坐标（允许连续观察全部其他模式），T 可任意大。原扩散 dX=b(X)ds+sqrt(2/V)dW、full stationary directional score s_e。设
```
Λ_e=−E<e,Db(X)e>,  k_e²=E||Db(X)e||², I_e=E s_e².
```
原矩给 k_e uniform upper；此前实际 full-score确定性路径 ramp 给 I_e/V≤(Λ_e+k_e)/2（k_e≥|Λ_e|）。

**初态与后续创新同时分部积分。** 给 φ∈C_c∞(F0) 与任意平滑 cylinder hidden-path test，构造线性化 shift v(t)=theta(t)e、theta(0)=1、theta(t)=exp(−k_e t)。初始实际 state shift 为 e，后续 noise-direction
 u(t)=sqrt(V/2)[theta'(t)e−theta(t) Db(X_t)e]
适应、square integrable。真实 Malliavin 双对偶：对于 joint test g(F0,H_path)，derivative exactly ∂_{F0} g（整个 hidden path shift 为零），初始分部积分与 adapted stochastic integral 给
```
E ∂_{F0}g = E[g(−s_e(X0)+∫ u dW)] .
```
初始 s_e 与后续 Itô score cross expectation 精确为0。通过 cylinder 密度与 L² bound，对真实 conditional law disintegration 得 conditional F0 score 平均平方（weak derivative）
```
E I(F0 | H_path) <= I_e + (V/2) E∫||theta'e−theta Db e||²
= I_e+(V/2)(k_e−Λ_e)(1−e^(−2k_e T))
<= V k_e .
```
末式用上面已证 actual score upper。这里不需要真实 hidden conditional density stationary，也不借用数据处理 KL 的高维坐标近似。任意长 T uniform；若考虑 T=∞，可用有限历史 increasing sigma fields、conditional score martingale projection/弱界闭包。低模 e 被排除是必要条件；若把它本身直接观测，则 shift 不再保持 hidden-path。

标准化 Z0=F0/sqrt(S) 得平均 conditional Fisher≤χ k_e。对一维 p，sup p≤sqrt(I(p))（p'=2 sqrt(p)(sqrt(p))'、Cauchy），因此任意隐藏整个未来路径的 estimator Zhat，任意 δ>0，
```
P(|Z0−Zhat(H_path)|≤δ) <= 2 δ sqrt(χ k_e).       (1)
```
并且 h(Z0|H_path)≥−.5 log(χ k_e)，h(Z0)≤.5 log(2πe_math) =>
 I(Z0;H_path) ≤ .5 log(2πe_math χ k_e)。
这是**实际全局隐藏轨迹的信息容量上界独立于观察时长**，而不只是固定局域探头的容量。有限 R 和原固定驱动真实法成立。它不能直接给 O(1) info，χ→∞ 时容量仍允许 log 发散，故不能冒充原慢临界排除。

### 与 ROUND04 真实精确 decoder 相结合

对 q 的 regular slow critical candidate，原最深窗 Λ_f≥.098，unweighted 亦成立，S→0 且 χ→∞。ROUND04 的两个隐藏时间平均量定义 exact cubic root estimator；其成功域 E_T=p_T'(m)≥.049 的概率≥p0>0 统一（unweighted stationarity 与直接 Λ lower，任意 T；|q0−m|≤r 失败 O(S)）。真实估计误差预算 e_R(T)=(1+1/T)√(1−m_q(T))+(χT)^(-1/2)。于是任意 δ>0
```
P(|Z0−Zhat|≤δ) >= p0−O(S)−C e_R(T)/δ .
```
取 δ=p0/(8 sqrt(k_max χ))，由 (1) 上界≤p0/4，得 **sqrt(χ) e_R(T)≥c>0**（常数不依 R 或 T）。对充分大固定 T0，任意 T≥T0（包括增长物理窗）扣除 T^-1/2 项后：
```
χ [1−m_q(T)] >= c' >0.
```
即真实慢临界候选必须具有**至少 1/χ 的不可消去 early-variogram floor**；等价 V∫ T²ω²/(1+T²ω²)dν_q≥c'。即使隐藏 global source 能预测 q，也不能在正概率上超出初始 soft shift Fisher 的精度。此结论不能消去低频发散 ν_H 的必需部分，不能证明实际 q 无临界。

## Gate 3：禁止一类无快成分的虚假单时钟 scaling

上式与 ROUND03 独立 Abel T_q 定义结合。若真实 χ~R^p，T_q~R^z 且声称在固定以上、远短于 T_q 的物理时窗上严格
 1−m_q(T) ≤ C (T/T_q)^γ
其中 γ>0，**且无额外 O(1/χ) 或更大 microscopic/fast spectral component**，则必须 γ z≤p。若 γ z>p，取 T_R→∞ 任意够慢 subpower（或小正 power 令 γ(z−α)>p），将使 χ(1−m_q(T_R))→0，与真实 hidden Fisher capacity+root decoder 矛盾。这不是断言 z≤p：真实 γ 可<1 或存在不可忽略 fast 贡献（例如 critical temporal scaling 的短时非解析）。因此简单以单指数 relaxation、物理 z=2 或工程固定 lag 同义，可能违反原物理时间约束。实际 z、γ 和 fast component 尚待判定。该定理与 ROUND03 的“真正 faster-than-static clock 必须有低频 current 放大”是互补的两侧物理限制。

### 共同径向的实际有限阶 weak-J² intensity witness

ROUND02 R3/R4 shared bare J² projected current 严格非零，ROUND05 精确证明它完全沿共同两实 intensity 坐标 radial。其真实二阶 weak signed flux measure J_s^[2] 有指数矩（finite-R 被动 Gibbs quartic tail；已有 s,q,D score 多项式增长界，conditional flux 由实际被动法积分）。若对每个 polynomial f(s1,s2) 和每个 i，∫ f J_i^[2]=0，则有限 signed flux 的 Laplace transform 在零邻域全系数零，解析唯一性推出每个 flux measure 为零，矛盾。因而至少存在**有限度 intensity polynomial f**、g=s_i，使 infinitesimal lag reversal slope 非零（未判最小 degree）。ROUND06 Laguerre noncentral detector channel 可以对这类有限度 witness 无偏检测 intensity moments。这严格排除了“所有有限阶共同二模 intensity 时反 coefficient 都因相位对称或 marginalization 消失”的解释。仍仅 R3/R4 真 weak short-lag；不能把它当 uniform finite-drive exponent，不能宣称 shared degree4 已证明非零。

## Gate 2：从实际瞬时 signed triad current 到原 frozen 物理 lag 的 first-generator remainder

对任意真实 finite-R stationary observables F,G in generator domain，D_FG(t)=E F(X0)G(Xt)−E G(X0)F(Xt)。actual L=S+A，真实 A F=j·∇F，
 ω_FG=D'_FG(0)=2 E[F j·∇G]。
精确且不需要 L² second generator：
```
D'_FG(t)=<P_t^*F,LG>−<P_t^*G,LF>
|D_FG(h)−h ω_FG|
 <= ∫_0^h (||P_t^*F−F||_2 ||LG||_2+||P_t^*G−G||_2 ||LF||_2)dt .
```
实际 conditional Jensen `||P_t^*F−F||_2²≤ E|F(X_t)−F(X0)|²`，不假设观测 Markov。ROUND03 已有真实 directional variogram bound d_C(T) for every original coordinate at t≤T，T≥h_phys=R²*.004。对标准化测量 mode 的固定次数 polynomial F,G，如果实际 normalized static all fixed moments uniformly bounded，则任给 γ∈(0,1)，telescoping multiple products、Hölder 取增量 L^{2+δ} 后由 L² variogram 与 higher moment interpolation，给
 ||P_t^*F−F||_2≤C_{γ,F} d_C(T)^γ。
F linear 时 γ=1，G degree2 取任意 γ<1。因而
```
|D_FG(h)| >= h [|ω_FG| − Cγ d_C(T)^γ (||LF||_2+||LG||_2)]_+ .       (2)
```
所有量均是原真实 drift/current/variogram，未以同 protocol OU kernel 近似传播；此非负判据可在 original frozen h 代数地检验（尽管当前真实跨 R bounds 尚未支付）。

选 B 的 distinct real components (或实虚组合) F=W_a W_b, G=W_c（W=真实标准化 latent mode）。LF=W_a L W_b+W_b L W_a（独立 mode 噪声交叉为零）。ω_B=2E[W_a W_b j_c/sqrt(S_c)] 为实际完整 stationary triad current。原独立正交 Gaussian detector，在一帧乘不同两模，另一帧乘第三模，实际 noisy reversal witness expectation 恰为 ε_a ε_b ε_c D_FG(h)（按具体 whitening coefficient）。若 uniform shrinking signal ratios 有上下界 ε_i~ε、moments 控制二阶 witness，则真实 R3-like midpoint KL inequality gives
 I_B ≥ c ε^6 h_phys² [|ω_B|−Cγ d_B(T)^γ (||LF||_2+||LG||_2)]_+²。
I_A 则由 ROUND03 actual physical current variogram 上界 I_A≤C ε^8 d_A² + higher-degree remainder。在存在统一严格的实际 bracket 下，两相机可直接比较；**原 fixed h 的传播余项从未知 second-generator 降为可观测 variogram 与 first-generator norms**。需要独立支付 actual signed ω_B, actual d_B, LF/LG 的跨尺度界，现不从 finite-R weak 非零冒充。原 R3 条件 IA<IB 证书不变。

全三关仍 OPEN。当前真低反馈与原临界族存在/排除仍为核心，跨尺度真实 signed triad 与共同强度 J² 竞争，以及 z/γ 与 detector convention 仍需实际结论。