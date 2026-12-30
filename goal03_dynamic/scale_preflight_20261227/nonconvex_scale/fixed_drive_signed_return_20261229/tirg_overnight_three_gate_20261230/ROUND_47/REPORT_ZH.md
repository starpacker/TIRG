# 夜间并行轮 47：原 R4/R5 归档给出实际 q-memory 曲率诊断；R5 表面负号被独立稳态恒等式揭穿

**Gate D OPEN，实际 first gate 仍未关闭。** 本轮读取原已授权零场静态开发数据（R4 192000、R5 96000 既往完成步；本轮 **0 新积分**）；尝试用可严格证伪 scalar Markov closure 的真实二阶半群缺口解释软慢化/隐藏反馈。R5 direct 风险看似产生显著负缺口，但同数据的生成元恒等式、实际有限时 increment noise 与分链分析证明这个负号的统计解释并不可靠。保留全部负结果，绝不将表面符号当成真实总体结论或 critical scaling。

## 1/3. Exact stationary q/low-block Markov curvature obstruction

真实原完整 generator L=b·∇+(1/V)Δ，q=零 Fourier mode，m=E q，f=q−m。令
  Λ=τ+E(q²+A)/6, A=∫(X−q)²,
  B=V E b_q², g(q)=E[b_q|q], u=V E g(q)², D=B−u=V E Var(b_q|q).
(实际 b_q derivative in q=-τ−(q²+A)/6; τ<0。)
Full stationary reverse generator L^*=b^rev·∇+(1/V)Δ, b^rev=−b+2s/V，真实 score s. By full IBP E[b_q s_q]=Λ. True covariance C(t)=E f(X0) f(Xt) has
  V C''(0)=V <L^* f,Lf>=−B+2Λ.
如果 scalar q 自身是真 stationary Markov continuous diffusion with same observed stationary density and diffusion coefficient 1/V, 则无边界稳态通量，g=∂_q log μ_q/V，其 generator reversible。相同 marginal Markov closure covariance C_M:
  V C_M''(0)=V E g²=u.
因此 exact population difference
  **Γ=V (C''(0)−C_M''(0))=2Λ−B−u=2Λ−2B+D.**
原 scalar q 精确 Markov 必须 Γ=0，故 **D=2(B−Λ)**. 这是 stationarity-preserving Markov closure 的必要条件，不是仅比较拟合误差好坏。若任意总体 predictor p(q) 的风险 ℛ=V E(b_q−p)^2 满足 ℛ<2(B−Λ)，由 D≤ℛ 严格推出 Γ<0，拒绝 exact Markov。

另一个独立 population upper 由 marginal scalar score matching:
  V E g²≥−V E p²−2 E p', 
所以
  **Γ≤ U_mom=2Λ−B+V E p²+2 E p'.**
在严格总体 stationary law 下，它与 direct upper U_dir=2Λ−2B+ℛ 完全相等（E b_q p=−E p'/V）。这允许真实数据上的交叉校验；不能因 direct upper 看似负就忽略另一等价估计。任意 q PDF variance S 还给 u≥1/(V S)=1/χ，故 Γ≤2Λ−B−1/χ，无需拟合。它不能证明 Markov when nonnegative，只是未排除。

推广到完整 low block U 与投影 P_U，r=b_U−E[b_U|U],h=s_U−E[s_U|U]：
  <f_i,L (1−P_U)L f_j>=E[r_i^rev r_j],
  r_i^rev=−r_i+2h_i/V.
故 trace curvature defect ×V=−D_U+2(Σ_i C_i−I_m/V)，C_i=−E∂_i b_i. 若观察真正 Markov，则该 projected semigroup defect matrix 全为0，不能只看 covariance clock；非零 antisym 还可定位隐藏 crossed memory。这一全 block 条件属真实理论，现有 raw 只保留 q drift，不能从低 Fourier movie 反推其他模式真实 full drift。

## 1/3. Actual archived diagnostic (no new physical data)

文件均为此前原零场固定驱动的静态 development archives，未增加任何物理轨迹：
| R | τ | raw scalar shape | 既往步 | raw SHA256 |
|---:|---|---|---:|---|
|4|−.234,−.20,−.175,−.15625|2667×2×4×4×12|192000|3aaf6afb005c9780f11f50a68085bfc924ceffc199af9e256aa05c275c8f4641|
|5|−.234,−.15625|2667×2×2×4×12|96000|a6c82184c0733c334f4ff448313ca2f6168a9c4cd7aa1bbea1d5ab8bcc3b424c|
轴为 time, coarse/fine, τ, independent-chain index, scalar columns (q,A,G,C,D4,B,E5,R2,Z,b_q,f,Lf). Retained physical dt=.048 according to archived protocol (same recorded cadence for both step resolutions; no new time-arrow sampling). No R6 incomplete path used. 原 binary trajectories 不上传，只有派生结果与可复现代码；统计均有限 burn development，不是总体 CI。

固定 degree 1,3,5 polynomial predictor，用其余3链拟合 q→b_q，在第4链上冻结评估 U_dir/U_mom。也独立用 q marginal score matching objective V E p²+2E p' 在 training chains 拟合 predictor（不能用 validation data 调参）。保留所有 degree、全部 τ、两分辨率、4 held chains、前后半段、固定16 physical-unit blocks 和4^4个 held-chain score 重采样；后者共享训练数据，仅描述性，非 bootstrap confidence interval。没有看符号后筛选。

### 关键实测：R5 表面负缺口 vs 真恒等式不一致

Fine-step, degree3, 4 held-chain scores平均（nat-free dimensionless curvature convention above）：
| R | τ | Λ | B | Markov 所需 D | direct 风险 ℛ | U_dir | U_mom |
|---:|---:|---:|---:|---:|---:|---:|---:|
|4|−.234|.36894|.37307|.00825|.02793|+.01968|+.04373|
|4|−.15625|.27577|.28090|.01027|.01831|+.00804|+.02641|
|5|−.234|.38073|.45178|.14210|.03553|**−.10657**|**+.04993**|
|5|−.15625|.28850|.35354|.13008|.02410|**−.10598**|**+.03038**|

Coarse R5 direct upper −.1098,−.1081，表面与 fine 相符；degree1/5 同样多为负。然而两种本应相等的总体估计 R5 相差 .15650/.13636。所有 fine R5 held-chain moment-form uppers 都正（deep [.02903,.07141]，shallow [.01416,.04671]）；direct upper 各有一链为正，前后半段与固定块亦符号分裂。四链重采样 direct U 约98.05%<0 并不能救回此结论，因为 score identities 未达同等统计精度；该重采样非独立 CI。独立 score matching 拟合在 R5 的 fine degree1 moment upper .0591/.0398，degree3 .1686/.1547，degree5 1.1183/3.7872（明显 held-out 高阶不稳定）。没有一个稳定的总体上界<0。

因此不能宣称 R5 已证明 Markov curvature negative 或随 R 增大 memory 增强。此前 theoretical D_force floor 与经验估计亦不得从非稳态/有限精度跳成总体。

### 为什么出现“假负号”：直接用原 q increment 做 finite-window identity audit

固定训练 predictor p，F'=p，真实连续 Itô：
  (2V/T)[F(q_T)−F(q_0)]
     =(2/T)∫[V b_q p+p']dt + (2sqrt(2V)/T)∫p dW.
左边可从 archived endpoints 直接算；identity discrepancy ℛ_mom−ℛ_dir 的时间积分形式就是第一项。因此有限窗口不必等于0，而且同一 Brownian realization 下相邻精度的差异可能高度相关。

用已有 q samples 的 deterministic **Euler increment residue proxy** M_proxy=(2V/T)Σ p(q_i)[Δq_i−dt b_i]，不声称它是记录的 exact Brownian noise（fine intermediate half-step drift 未保存）。比较 discrepancy≈endpoint−M_proxy：
| R | τ | ℛ_mom−ℛ_dir | endpoint | M_proxy | identity remainder |
|---:|---:|---:|---:|---:|---:|
|4|−.234|+.02405|+.01769|−.02785|−.02149|
|4|−.15625|+.01837|+.02053|−.01323|−.01539|
|5|−.234|**+.15650**|+.00129|**−.15761**|−.00240|
|5|−.15625|**+.13636**|+.00074|**−.13657**|−.00096|
原 R5 大 discrepancy 几乎完全由有限窗口 realization 的 increment-residue term 捕捉，剩余 <.0025；不能据其直接负缺口断言 true stationary memory。样本 nominal martingale identity 的单链 SD（sqrt[8V average p²/T]）约 .1605/.1426；这里只作为波动尺度，不是严格置信区间。原 scalar quadratic IBP discrepancy 1+V average[(q−mean q)b] 两端 fine R5 均值 −.1606、−.1725，另说明 stationarity identities 的统计误差未收紧。均值端点漂移不是该大 discrepancy 的主要观察项；也不能从此断言已经 exact burn-in。

核对 paired design：原 coarse/fine q increment-residue correlation at all matched τ & chains ≥.999979 左右，跨 τ 同 chain 同 resolution ≥.999996998。故粗细积分与多 τ 符号相近**远非多个独立统计重复**。保持原 paired noise 优点（数值差分比较），但绝不能用其增加总体独立样本数，也不能把低 step 复算当作 true population confidence。

### 不依赖瞬时 drift 的有限 lag Markov test

真实 scalar reversible Markov 情形，给定 q_t，q_{t−s},q_{t+s} 条件 iid；对任何冻结 predictor p(q_t)，
  E[(q_{t−s}−p(q_t))(q_{t+s}−p(q_t))]
    = E[(E[q_{t+s}|q_t]−p(q_t))²]≥0.
因此任何严格负 population 值即足以排除 stationary scalar reversible Markov；原 scalar continuous Markov diffusion 必须 reversible（zero marginal flux）。无小 lag Taylor 假设。用原档案在固定 lags .048,.096,.192,.384,.768,1.536,3.072 physical 上，从其余3链独立拟合两端平均值，并在第4链计算 signed cross product，直接用相邻 residual 避免大 covariance subtraction。报告 scale V/s² 仅作比较，另存 raw derived summaries。

例如 fine degree3 R5 deep 7 lag 平均依次 −.2009,+.5246,+.1865,+.0780,+.1117,+.0703,−.0080；shallow −.2178,+.5176,+.1792,+.0654,+.1023,+.0623,−.0172。没有一组能在该 lag、全部 chains 及前后半段给严格同号总体证书。R4 多个小 lag nominal negative，同样 chain/half 符号不稳定。保留全 lag，不择最好的一项作为“发现”。即使将来 true negative 成立，说明 projection memory，不自动等于 irreversible arrow 或临界指数；平衡耦合也可含此记忆。

## 判决 / next proof debt

真实 Gate1 zero-field fixed-drive ξ 发散/恢复力是否消失仍未被证实。此轮有明确 audit 发现：R5 apparent negative memory curvature 是无法由当前静态记录可靠分辨的量；其 direct sign 与独立 moment formulation 冲突，并可由真实采样 realization 的离散增量噪声项解释。不要继续利用同一 paired archive 整理出漂亮但伪独立的 PASS。优先寻找严格 actual generator inequality 或从既有记录蒸馏 finite-time martingale control，而非追加积分（用户已禁止）。Gate2 仍只有 R3 conditional same-box ordering；Gate3 仍无真正 critical independent z/θ、Jp dominance 或 singular EPR. 

复现：在保存原已授权档案的目录 root，运行 `python static_memory_reanalysis.py --root <root>`；默认输出 script 同目录 RESULTS.json（全部聚合统计，不含原 trajectory samples），再运行 `python compact_summary.py` 得 SUMMARY.json。本提交仅小型 derived summary 与脚本，不上传既往 raw NPZ。0 新物理积分，确认集封存，Gate D OPEN。
