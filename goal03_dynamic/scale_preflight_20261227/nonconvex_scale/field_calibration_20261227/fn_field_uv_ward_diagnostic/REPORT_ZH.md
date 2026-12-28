# 真实 UV bracket Ward 第二时间正确子：旧静态均值分解与低模 counterterm

**只读既有获批 calibrated R3/R4/R5 两个 old roots 的无序 coarse/fine full-state snapshots（4链×150）；无新积分、物理轨迹、时间箭头、确认，非原 H=0 单盒。** 使用 native actual field polynomial 数学计算，不调用原 step/solve。原真正 time-corrector 定理见 `fn_history_rg_block/ACTUAL_UV_BRACKET_TIME_CORRECTOR_ZH.md`；这里只检查其静态均值各项的名义量级与 generator stationary residual，不能检查实际时间 bracket integrals/concentration。

## 1. 严格逐状态 algebra 与数据核验

U_R={q retained: |q|≥ηR}，η=.5 主与.7 sensitivity，I={q∈U_R:k−q∈U_R}, symmetric weights w=(1_I(q)+1_I(−q))/2。Z_I=Σw|Xq|², A_I=Σw|Xq|²/Kq, C_I=Σw Re(bar Xq Pφ³_q)/Kq，U_I=Σw Re(bar Xq P|∇φ|²_q)/Kq。原 Fourier covariance complex normalization 给 LS_q=2+2Re(barXq bq)；全真实 drift 的逐状态数学 Ward：

L A_I = 2Σw/K −2Z_I −2rA_I −(u/3)C_I +2gU_I.

按每 root/level（及 leave-one-chain）自身 μZ=E_sample Σ|X|² 计算 r_eff=r+u μZ/2，得到带显式 stationary residual 的实际旧均值恒等式

`g² E Z_I = kinetic_det −g² r_eff E A_I −g²u/6 E(C_I−3 μZ A_I) +g³ E U_I −g² E L A_I/2`。

原六 raw snapshot SHA 核验。Native actual b 与独立 φ³/φKφ−Kφ²/2 的 polynomial reconstruction 最大误差1.424e−14；72 root×δ×η×K 行、全 orientations/state Ward pointwise max5.225e−15，symmetry power check。同一实际旧状态下 algebra 恒等不证明 E L A_I=0。所有 orientation 先平均并只按4老链 jackknife。此处 g²Z_I 是真实 bracket 的半规范（原 complex total bracket=2g² Z_I）。

## 2. 真实高壳各项名义范围

每项除以 deterministic kinetic leading (g²Σw/K)，fine 两根×三个 fixed K 的百分比范围（不是置信区间）：

|R, η|effective mass|centered quartic|active|stationarity residual|total/kinetic|
|---|---:|---:|---:|---:|---:|
|3,.5|−6.62%–−6.18%|+.0303%–+.0424%|−.0137%–+.0017%|−.034%–+.546%|93.39%–94.36%|
|4,.5|−4.53%–−4.17%|+.0610%–+.0699%|+.0244%–+.0292%|−.141%–+.0471%|95.43%–95.83%|
|5,.5|−2.53%–−2.41%|+.0794%–+.1059%|+.0117%–+.0254%|−.0574%–+.0958%|97.55%–97.79%|
|3,.7|−5.38%–−5.22%|+.0196%–+.0411%|−.00319%–+.0126%|−.301%–+.544%|94.41%–95.30%|
|4,.7|−3.05%–−2.89%|+.0343%–+.0408%|+.00842%–+.0100%|−.399%–+.0764%|96.74%–97.10%|
|5,.7|−1.895%–−1.868%|+.0430%–+.0595%|+.00587%–+.00922%|+.0117%–+.2256%|98.21%–98.40%|

η=.5 stationarity residual chain SE 最大 R3 .395%、R4 .303%、R5 .512%（均为 leading 百分比）；η=.7 最大 .845%/.557%/.308%。旧名义均值显示 **effective mass correction 显著大于 centered quartic 和 active 项**，后两项能在 mean bracket 小，但绝对/时间波动不因此消失。Mean residual 较小且受 finite-burn/链噪声；不能假设严格0。高壳 matched deterministic mean 非单调 R：η=.5 K9 actual finite sphere kinetic leading .00051383/.00068586/.00060281 vs asymptotic Riemann sum .0008377580；fixed k 的几何 cutoff 边界显著。所有K、两个根、coarse/fine 和实际有号残差完整保留。

## 3. 真实低模 centered spin Ward 关系

固定 K9/18/45，P_k=E_sample |X_k|²，平移对称下真实非零 charge 均值应0（旧根 state/orbit平均）。同 actual L S 给

`K_k+r_eff = 1/P_k −(u/6)Re E[barX(C−3 μZ X)]/P_k +g Re E[barX U]/P_k − E L|X_k|²/(2P_k)`。

最后一项真实恒稳才为0。旧 fine r_eff=R3 3.07080/3.07673、R4 2.98266/2.85327、R5 2.96577/2.97987，r_eff/R²=.3412–.3419→.1783–.1864→.11863–.11919。低壳 1/P_k−K 实际2.07–3.68左右，受其他 centered self energy 和 stationary residual影响，不是独立 r_eff。举 R5 K45，两根 quartic term +.1690/+.1506，active+.05191/+.05333，stationary residual −.6601/+.7095（chain SE .64095/.72191）；R4 K18 residual +.3643/−.8814（SE .148/.405）。这是实际低壳 finite-burn/数值均值不够稳定的警告，不能将相似 ξ/L 匹配强行作为 r_eff 精确标定。Across k 差分确实代数消去 r_eff，却保留 centered nonlinear/active和 residual。

## 4. 限制与下一数学债

当前 old static 诊断支持在这些三个 R 盒里 mass-renormalized high mean 近似；不能外推 r_eff/R²→0、centered covariance 的时间 concentration、任何 actual subpower uniform bound。要把 UV leading bracket 当作真正 constant-intensity reservoir，须证明实际 stationary mean Ward residual=0（真总体），高壳 weighted Wick residual moments/time integrability 与 actual forward/backward feedback signed cancellation。低模 ξ/L 匹配只约束 actual low spin self-energy，不足以固定独立物理 thermal p_R。36 low-mode row、72 high-mode row、完整 chain SE、六 old receipt hashes和所有负例均保存。未新增物理，Gate D 不变。

## 5. 追加：mean 小不等于 instantaneous/timed residual 小

按 parent 请求的 independent static RMS 检查：η=.5 fine 同一旧6根，分别在每个状态和每个 shell orientation 计算四项相对于 kinetic 的比率，再 pooled mean-square；**不先把 orientation 平均再算 RMS**，因此不是因 orbit smoothing 人为消除实际几何波动。μZ 每 held root，jackknife 每次重算。下表是两个 root×三个 k 的状态RMS范围（非 chain mean SE）：

|R|mass RMS|centered quartic RMS|active RMS|瞬时 −LA/2 RMS|
|---|---:|---:|---:|---:|
|3|6.28%–6.79%|.661%–.809%|.245%–.320%|16.67%–20.12%|
|4|4.21%–4.60%|.665%–.779%|.230%–.305%|11.10%–14.23%|
|5|2.42%–2.54%|.503%–.550%|.126%–.164%|7.39%–9.29%|

尤其 centered quartic 和 active terms 的瞬时波动显著超过其 mean，instantaneous generator residual RMS 不小而 nominal mean≈0。虽随有限 R 范围下降，仍无法单由静态估计证明积分时间 concentration，实际 time-corrector boundary/martingale 路径定理与 nonlinear remainder 尚须配合。`WARD_STATE_RMS.json` 全18个 fine root×shell，含各 term RMS、SD、mean、RMS chain jackknife SE，原数据完全不变。无新增动态。
