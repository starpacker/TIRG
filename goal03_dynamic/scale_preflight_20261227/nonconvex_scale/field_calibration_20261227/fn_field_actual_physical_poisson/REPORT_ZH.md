# 独立物理质量/场响应：实际生成元 Poisson 静态交叉根诊断

**仅原已批准 independent calibrated R3/R4/R5 各两根的无序旧静态场；无新积分/真实参数干预、无确认。这里是实际生成元的旧数据数学诊断，不是已证明真实总体响应、原零场结果或 RG 指数。** 固定真实 r,H,u,g、工程 K=9|k|²。根据 `ACTUAL_PHYSICAL_MASS_RESPONSE_MATCHING_ZH.md` 的真实 physical gradient perturbation：O_X=X_k, O_E=(1/2)Pφ²_k；F_H=P e^{ikx}, F_r=−P(e^{ikx}φ)。复杂 charge notation 是实 cosine/sine 微扰的自行复化（对称平均后相同 susceptibility），不是任意观测比值。k≠0 时当地质量与当地补偿场使用同一 k，**不是** 把均匀 H 直接作用于非零 k。uniform α₀=−χ_Xr(0)/χ_XH(0)，应用至 k 的 χ_Xr^cal(k)=χ_Xr(k)+α₀χ_XH(k)。另报告 E 响应与 ordinary gradient response 的 Schur。

## 方法及生成元校验

真实连续 L=Δ+b·∇（untamed drift，从已批准静态状态逐点数学求值，不调用 step_noise/prop/solve）。若 Lψ=O−Eρ O，则 true differentiable stationary χ=−Eρ(F·∇ψ)。每种 R、K=0,9,18,45：同 charge polynomial basis 为 X_k、所有可行 Fourier pair p+q=k 按无向 shell 组平均、X0×pair 和 X_k×shell radial power。Generic Fourier/cubic basis，不直接提供理论系数。通过乘积 Gaussian diffusion contractions 精确 L，physical ∂ψ·F 逐项解析。比较三种：OU 解析逆（m=2.90781458）；actual quadratic；actual cubic。所有实际拟合只用另一根 fine 数据，固定 normalized ridge1e−5，实系数同时拟合 real/imag、同 shell cubic orbit；held root 的 coarse、fine 仅评估。k0 训练目标去均值，其他 k 由真实平移对称 mean0。各根实际 held residual、E Lψ（真实恒稳应为0）及响应完整保留。4 old chains、150 states per chain（相关），orientation 不是独立样本。Pure mathematical OU fixture 在4种 charge 解析逆 residual <4.45e−16。

## Fine 结果：actual cubic，局部校准后 mass-to-spin（括号为4链 jackknife SE，非总体 CI）

| R/root | α0 | K9 C_Xr^cal | K18 C_Xr^cal | K45 C_Xr^cal |
|---|---:|---:|---:|---:|
|3/1131|+.11340 (.11962)|+.0004067 (.0002044)|+.0006542 (.0001749)|+.0005734 (.0001248)|
|3/1132|−.11041 (.08358)|+.0013244 (.0000653)|+.0012477 (.0000769)|+.0009405 (.0000627)|
|4/1141|+.09884 (.14621)|−.0014060 (.0011116)|−.0006157 (.0007701)|+.0001156 (.0003853)|
|4/1142|−.09708 (.03685)|+.0011435 (.0000758)|+.0010370 (.0000553)|+.0008670 (.0000411)|
|5/1151|−.13016 (.05443)|+.0009096 (.0002116)|+.0009799 (.0001487)|+.0008566 (.0000928)|
|5/1152|−.00687 (.05426)|+.0010923 (.0001146)|+.0009212 (.0001172)|+.0008268 (.0000809)|

表中 α₀ 每根从对应 held root 响应估计（ψ 系数来自另一根），同根应用是一项 nominal 校准诊断，不是独立 α_0 精确标定。交叉使用另一根的 α₀ 作敏感性（两个 ψ fit 彼此交叉，不是假装完全独立 calibration）：R3 K9 变为 −.01815/+ .01988，R4 K9 −.01785/+ .01768，R5 K9 +.01132/−.00928；均远大于表中 tiny signal，符号/稳定性不能迁移。R4 根1141与1142实际标定后也有相反符号。因而不能从若干同根 positive nominal 推断真正跨尺度 p_R、或拟合 θ。

Normalized C_Xr^cal /χ_XH（数学物理无量纲诊断的一个，其中 r,H 单位已限定，**不等同 Wilson p_R**）：R3 K9 .00490/.01598, K18 .01378/.02628, K45 .02756/.04520；R4 K9 −.01675/+.01355，K18 −.01286/+.02163，K45 .00554/.04149；R5 K9 .01078/.01298, K18 .02045/.01925, K45 .04102/.03961。χ_XH 的低 charge 数值随 K 明显且各根一致（例如 R3 K9≈.0829,K45≈.0208），但 mixing 微小，误差主导。

Ordinary gradient Gram 采用 (∇X,∇E) 对应 H 与负质量方向，非对称 response 下 Schur −χ_Er+χ_EH χ_Xr/χ_XH 在所有24 fine root×K 均正名义：R3 K0 .09844/.09303,K9 .06197/.06036,K18 .04845/.04750,K45 .02878/.02843；R4与R5正亦全保留。不是 physical p 的证明。Local compensation α₀ 与逐 k Schur 是不同数学量，已分开。

## Actual L residual improvement and certification price

R3 fine k9 OU spin/E normalized residual≈.085–.092/.106，actual cubic=.038/.063–.065；k45从.027–.028/.056降到.017/.042。R5 真正非凸旧根 k0 OU .355–.392/.312–.322，actual cubic仍 .192–.231/.184–.189；k9 OU .172–.179/.197–.202→.093–.095/.120–.124。说明 actual polynomial inverse 可降低旧样本回归残差，但远非收敛真 Poisson。

根给出的真实 R3 stationary 性质: 若 Lψ=O−μO+R (centered), 真实 Poincaré gap≥r，则 χ误差≤||F||₂ ||R||₂/√r（Dirichlet 与 Poincaré，skew项积分零）。将旧 snapshot empirical R 与 physical F norm 仅作为费用量级: R3 K9 χ_Xr 响应 fee约.0152/.0154；K18 .00833/.00822；K45 .00289/.00286，均大于 nominal local response，且 α0 误差进一步恶化。真实总体 R²/F² 界、numerical stationary-burn discrepancy 均未支付，**这些只是 empirical would-be 费，不是严格上界**。R4/R5 r<0，未借用 R3 contraction/gap。

复算与证据：六原 raw receipt SHA checked；所有48 root×K×δ（每组三种方法）完整 JSON、系数、chain-level response、coarse/fine、post-process jackknife、crossalpha sensitivity 与 OU fixture 保留，避免筛符号。已找到实际 generator 近似可行性，但物理标定方向仍不稳定，真实响应的 signed inverse 或独立已批准校准需要进一步严格控制。未执行任何实际参数 modulation；Gate D 不变。
