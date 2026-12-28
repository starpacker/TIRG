# 原 R5 固定物理参数的质量→自旋混合 susceptibility 与实际 spin-energy matching 开发

**状态：真实 interacting 公式、严格双边保守弱响应区间；所有完整响应区间跨零。** 不新增物理轨迹、确认或新相机，不宣称 p RG 场或 θ。Gaussian 校准公式与 actual μ 严格分离。

## 1. 实际空间质量源与统一零均值校准

弱活性 g，B=V+H1(r)e0（不含 g），真实偶被动 μ_r，A=−Lμ，δμ 加权负散度，χ=A^-1 δμB，V_s=B−∇χ。χ 是实际 stationary density 的一阶弱响应。统一 Σ 源校准 Eχ X0=0 给 H1=−<V,∇A^-1 X0>/S0，S0=EμX0²；因为 A X0=δμ e0，H1 线性势部分恰为 H1 X0。定义 M_k=(φ²)_k/2, ψ_k=A^-1 X_-k，S_k=E X_kX_-k。空间质量扰动 U_η=U+η M_k，按 uniform calibration derivative 补偿同波矢 H1'(r)。复源可由实/虚极化定义。

对 A_η χ_η=δ_{μ_η}B_η 真微分，A'=∇M_k·∇, δ'=∇M_k·，故
A χ'=δμ B' + V_s·∇M_k。
物理 spin response 的混合导数为 H1' S_k+T_k，
T_k=<ψ_k,V_s·∇M_k>−Cov_μ(χ X_-k,M_k)
   =−Eμ[M_k V_s·∇ψ_k]−Cov_μ(χ X_-k,M_k).
Uniform k=0 calibration 强制 H1'=−T0/S0。因此 **T_cal(k)=T_k−(S_k/S0)T0**。这是实际 passive interaction 非微扰、弱 g 的 gauge-independent susceptibility；未证明符号。Gaussian 正差平方恒等式在 interacting 时不存在直接替换：真 solenoidal signed 与 connected static covariance 均需支付。这里没有把 coordinate readout λ 当作实际 p。

## 2. 较简单的物理 E composite 自旋能量弱响应

采用原 R5 binary physical g,H,r,u，单位 ε 倍率（因此结果含 physical g）。对弱 uniform 校准 χ_cal，χ_cal 是任意参考 H 计算的 χ_ref 扣去 <χ_ref,x>/S0 的线性势投影，所以 Eχ_cal X0=0。对 k≠0 的物理 G=X_k(φ²)_-k/2，其 Gaussian Wick cubic G3=G−s_k X0，校准下实际弱 covariance 恰为 Eμχ_cal G3。该 E composite 不代表额外相机观测，且全局 G3 非零不推出 camera-compatible p channel 非零。

三 k=(1,0,0)/(1,1,0)/(1,2,0) 尺度的 exact Gaussian 物理-g-scaled means .000798422252/.000622040788/.000352016266；orbit average（真实 μ 立方对称）。ψ_G=A_G^-1 G3。对 actual Rψ=(A−A_G)ψ_G，
T=Eμ B_cal·∇ψ_G−Eμχ_cal Rψ。
Rψ 的 degree1 纯线性零模严格不贡献（校准），degree3/5 仍需支付。

k45 第一 trial exact signed scalar B_ref·∇ψ_G，656746 quartic Wick words，Gaussian mean .000352016266，sd≤.000245672865；actual μ CV transfer 给 **[.000186523422,.000517509110]**，严格正 trial，不是完整响应。实际 non-linear residual L2≤.002278911108；重跑 upstream exact 二尺度 gap 用实际 binary r,u（engineering gap≥.756762654202），combined χ_G L2≤.217805905、Y≤.273907074，故 ||χ_cal||₂≤.532670191。Hcal−Href 的 absolute shift≤.967845559（S0 actual lower .30290375998）；Eμ∂0 ψ_G abs≤4.11155e−5，H shift fee≤3.97934e−5。残差费≤.001213909，大于正 trial。

第二固定 Poisson correction：精确展开 Rψ 的 degree3，令 ψ2=A_G^-1(G3−Rψ,3)，不改物理 observable。Gaussian signed correction Eνχ_G Rψ,3=+4.340887300e−5，generated pure zero cubic coeff .000352388797（不能用线性 calibration 消）。第二 actual scalar trial interval [.000155346021,.000461868764]，true non-linear residual L2 降至 .001450377711。仍太大，FINAL_INTERVALS 保守真 response 跨零。并非证明实际响应为零，只说明该 norm-only 方法不闭合。

## 3. 四固定 camera-compatible planar triads

从根 GAUSSIAN_A_CAMERA_CHANNEL_MATCHING.json 原四条 triads（不筛选），G 为每条 triad 的完整 cubic orbit 平均（同化实际 value，未增加测量）。无零腿，ψ_G 无零导数，故 scalar trial 真 uniform H shift **恰为零**。实际 Rψ degree1 同样由校准消除。raw CV trial 全跨零；对 scalar B·∇ψ_G（degree2/4）进一步做真 binary interaction Poisson control，以下均为 actual passive mean 的严格 interval：
- triad0 (-2,-2,0),(1,0,0),(1,2,0): [+1.899819e−6,+4.271098e−6]，正 trial。
- dominant triad1 (-1,-1,0),(0,1,0),(1,0,0): [−2.174950e−5,+5.156445e−5]。
- triad2 (-1,-1,0),(0,-1,0),(1,2,0): [−3.224938e−6,+6.789835e−6]。
- triad3 (-1,-1,0),(-1,-1,0),(2,2,0): [−3.218228e−6,+1.830693e−6]。

True non-linear residual actual L2 upper 0/1/2/3 分别 .000128954/.001910666/.000388909/.000286721。χ_cal bound 乘入仍显著超 margin；FINAL_INTERVALS 保留全部真 response interval，均跨零。Dominant Gaussian positivity 无法直接转实际。全 E 的正 trial 也不能作为 hidden triad 足够匹配的依据。

## 4. 验证/边界

Exact rational Fourier coefficients，native long-double signed/absolute-mass guard 及 upstream tested rank-overlap engine。从物理 Gaussian mean独立有理求和与 scalar native mean 相合。全部 actual density 使用先前认证 μ/ν D2/4/6/8，actual binary gap replay，不借物理样本。Second trial 不修改 G 或校准。没有完成 true Poisson residual 的有号 high-mode dual，也没有建立实际 mass modulation T_k/T0 的二重 inverse 数值，更未证明 physical RG matching。后续应针对 signed residual pair 而非仅买更多同类 moments 或改相机。

复算：g++ -O3 -std=c++17 scalar_trial.cpp -o scalar_trial；python gaussian_energy.py；python scalar_trial.py；python poisson_residual.py；python binary_gap.py；python calibration_bound.py；python signed_residual_reference.py；python second_trial.py；python triad_trials.py；python triad_residuals.py；python triad_scalar_control.py；python final_intervals.py。
