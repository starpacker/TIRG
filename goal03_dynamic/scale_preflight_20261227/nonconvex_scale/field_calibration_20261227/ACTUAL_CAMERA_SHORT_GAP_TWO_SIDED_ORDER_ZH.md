# 真 active noisy movie 的短帧距精确二次阶：R3 两相机均通过定性阶数
固定真实 finite-R stationary diffusion D=1，原相机线性 O=CX、原独立 Gaussian detector Γ、五帧时间 0,h,…,4h。以下 h→0 是数学尺度 family，并未改变 frozen .004 experiment、不采样。前轮已严格实际 projected B current nonzero R3–6；新 A R3 exact tail circulation contradiction 已封存，actual projected A current nonzero R3（不是读出替代或 Gaussian）。下面补足严格 upper，使二次阶结论不依赖 full DQM expansion。

## 1. 真 forward 与 reverse 同噪声耦合给直接 O(h²) KL upper
令 X,Z 从同一真实 stationary ρ 初值开始，分别以真实 forward b 与 reverse b†=2∇logρ−b，采用同一个 Brownian W。两漂移 smooth local、stationary nonexplosive；共同噪声耦合存在，边缘分别真实 forward/reverse。差
 X_t−Z_t=∫₀ᵗ [b(X_s)−b†(Z_s)]ds.
设 Cw=Γ^-1/2 C。Cauchy 和真实 stationarity 给
 E||Cw (X_t−Z_t)||² ≤ 2t²[Eρ||Cw b||²+Eρ||Cw b†||²].
实际 Fisher 与 polynomial drift 矩有限，右边每 finite R 严格有限；不假定 uniform R。条件于 joint latent five-frame pair，forward/reverse 两 detector laws 均为同 covariance 的 Gaussian translations。共同隐耦合数据处理直接给
 I_R(h)=KL(P_Y||Q_Y)
 ≤½ Σ_(i=0)^4 E||Cw(X_ih−Z_ih)||²
 ≤ **30 h² [Eρ||Cw b||²+Eρ||Cw b†||²]**.
这里不是 KL 三角 inequality，不用 reference stationary density，也不需要 detector-tail DQM。真实 reverse score 仅需已证明 finite Fisher；若欲精确 constant 仍需低模 drift moments。

## 2. 真实 visible projected current 非零 ⇒ 匹配 Ω(h²)
若 conditional current c_O=E[Cv|CX] 非零，Gaussian smoothing 注入性给存在 bounded 原五帧 reversal-odd characteristic test，使 Δ E T=m h+o(h), m≠0（见 actual B/A tail proof 与 transverse formula）。Pinsker gives I_R(h)≥½(Δ E T)²，故 liminf I_R/h²≥m²/2>0。结合上界，**I_R(h)=Θ_R(h²)**。
因此在真实 R3，A 与 B 原相机的 actual short-time temporal order 相同（两个 q=1）；真实 B 此结论也在 R4–6。此为数学充分短时方向辨识，不是 .004 的数值验收，也不是 I/h² limit 已证明；两个有限正上下界已经确定阶数。真实 R4–6 A 可见 current 仍未证（R3 的 hidden-flat slice 条件在更大 cutoff 失效）。

## 3. 对 critical time normalization 的正确含义
之前 exact same-budget Gaussian counterexample 说明若 q_A≠q_B 且 z>2，原工程帧距可能带额外指数 2(q_A−q_B)(z−2)。此处真实 R3 双相机 q=1，第一次证明共同短时阶在真实模型**至少一个实际尺度**成立，而不再只有 Gaussian。要将该消除推广到待证 critical limit，仍需 actual R-uniform positive weak contrasts、uniform upper/remainder、A 其他尺度及 τ_R normalization、真正 Jp 支配性。不能只因 R3 结果就删除 exponent correction 或宣称 Gate D。

无新增物理采样；Gate D NOT PASS。
