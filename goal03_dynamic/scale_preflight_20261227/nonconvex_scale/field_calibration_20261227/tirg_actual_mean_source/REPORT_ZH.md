# 原 H=0 真实主动 M1：零模均值诱导的 gradient cubic 源，完全同一物理观测

**非微扰、原 R3 实际 stationary continuous H=0**。本项是同一真实模型的坐标平移，不新增/调整外场、质量或相机，不把独立校准的另一物理协议混进原模型。所有非零 Fourier 观测与 detector noise unchanged，原 A/B 任意帧电影分布（含 KL）逐路径相同。

原实正交 Fourier potential:
    b(X)=−(K+r)X−uPφ³/6+λ Vλ(X)+J VJ(X)+H e0,
    Vλ=−P|∇φ|²−2P(φ Δφ), VJ=2P(φ Δφ), K=−Δ.
原 active M1 λ=J=−g，合成 +gP|∇φ|²。

取 m=Eρ X0 为原真实 stationary mean，Y=X−m e0，ψ=φ−m。真实 SDE（噪声不变）逐项精确变为

    b_cent(Y)=−{[1−2m(λ−J)]K + r+u m²/2}Y
              −uPψ³/6 + λ Vλ(Y)+J VJ(Y)
              −(u m/2)Pψ² + [H−r m−u m³/6] e0.

因为 Vλ 平移增加 +2mKY，VJ 增加 −2mKY；原固定 λ=J 时两者精确抵消，active 顶点保持原样。由原实际 Y mean0 的零模平衡，

    H_cent = (u/6) E∫ψ³ + (u m/2) E∫ψ² − (λ−2J)E∫|∇ψ|².

因此 gradient quadratic drift −(u m/2)Pψ²（对应 cubic potential 的真实梯度）是原非零均值在同一物理动力学中**必然诱导的源**。此处原 H=0 不等于真实中心表示场项为零。非零模 camera 的每条路径都没有被改变。

对于 independently calibrated H/r 分支，若实际 m 接近零，此特定诱导项被 suppress，但那是物理参数已改变的不同协议；不可以从同一坐标平移推断独立校准成功，也不可以把 p_m=−um/2 直接等同于最终 RG p_R eigenfield（仍需独立物理响应和 mixing 证明）。特别不能为让箭头好看而调 m。

## 原 R3 实际证书定价

使用前面原 active .02 真密度定理的 recoverable Gaussian σ-density radius、真实 cubic projected g4 center，仅一阶 X0 polynomial，由既有精确 rational Wick 前缀复算。严格交叉两个旧密度区间，m∈[0.632579631967,1.033299189776]。于是原真实 stationary 同一模型在中心坐标中：

|量|严格外区间|
|---|---:|
| m |[.632579631967,1.033299189776]|
| gradient quadratic coefficient −um/2 |[−.516649594888,−.316289815983]|
| mass r+um²/2 |[1.200078495390,1.533853607796]|
| center field H−rm−um³/6 |[−1.217176023241,−.674768158960]|

m 非零、gradient quadratic 源严格非零；是 exact real finite-box result，不是 Gaussian 近似。不能比较 raw p_m 与 g 的数值大小来主张主导（算符导数/量纲不同）。原 R3 IA<IB 证据、固定 .004、相机、噪声与原 H0 均保持。与 Gaussian local Taylor 中已证明的 field tadpole × quartic-induced cubic 机制相符，但这是实际非微扰代数，不证明其在真实 fixed-drive F_h 的 signed coefficient 或临界尺度主导。只说明真实 p/J 分离时应把 mean-induced gradient source 纳入物理账本；不能凭静态单探针补偿抹去。

复算 mean_price.py，MEAN_SOURCE_PRICE.json 含 exact mean rationals。零新增物理积分，确认不动，Gate D 未通过。

## 物理场/质量响应的同一坐标账本

如果在独立授权的物理参数 family 中 m(H) 可微，真实中心密度分数满足
    ∂_H log ρ_cent(y)=s_H(y+m e0)+m_H ∂_0 logρ(y+m e0).
对于固定原 λ=J、r,u，中心漂移的真实 H 切向为
    ∂_H b_cent = e0 + m_H[−(r+u m²/2)e0−u mY−(u/2)Pψ²].
所以物理共轭场的切向除了显式常数外，还精确带有 mean-induced thermal 和 gradient cubic 源；坐标 translation score 必须一起记账。这不假定 susceptibility m_H 的符号或规模，亦不等同 true static Schur response；actual calibration 仍要独立估计，不能根据箭头选择。

## 复用此前更强真实原 R3 8×8 joint dual（非新物理）

前置独立已核验的 [original thermal center band report](https://github.com/starpacker/TIRG/blob/0f258086deeb492ae5724e1c47e6b37bcab86eef/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/fn_history_original_thermal_center_band/REPORT_ZH.md) 给同一原 H=0 实际 true mean m∈[.8155494964047,.8518419727795]（exact 8×8 joint inverse support；本次仅复用旧证明，不重建 graph）。将此更强区间代入完全同一 algebra：

|中心坐标量|更强严格外区间|
|---|---:|
| gradient quadratic coefficient −um/2 |[−.42592098638975,−.40777474820235]|
| mass r+um²/2 |[1.33256049054297,1.36281737329444]|
| center field H−rm−um³/6 |[−.95486299512144,−.90595600993350]|

初始小型 g4 单独证明仍保留为独立宽区间；更强旧 dual 说明 source 的真非零性无需另购/重算物理。依然不是实际 p_R 或 critical arrow coefficient。
