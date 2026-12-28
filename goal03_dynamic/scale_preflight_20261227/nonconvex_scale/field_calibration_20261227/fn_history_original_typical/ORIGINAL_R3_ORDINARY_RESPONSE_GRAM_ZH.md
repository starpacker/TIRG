# 强收缩原 R3：普通物理场/质量响应矩阵严格非退化
这是原真实连续非可逆 Galerkin 的数学结果，非 passive/OU 模型。原 r=u=1,H=0,g=.02、123实模，已有 actual R3 加权 Bernstein 38 SOS 与均匀同步收缩 Db_sym≤−r I。无新增物理积分。可用于独立物理 thermal/field 归一化，不能当作实际 p_R 的临界幂律。

## 1. 所有实际 gradient probes 的普通 susceptibility
固定空间真实 normalized harmonic f，定义实际物理势 U_H=<f,X>、U_r=−(1/2)∫ f φ²。加 η_j∇U_j 到实际漂移，相当于物理外场/质量 modulation。U_j 的 Hessian 有界，小 η 下保留 strict contraction；stationary pullback 的线性敏感度或之前 actual analytic density response 给 centered derivative。沿同一真实 Brownian 路径，stationary sensitivity Y_j 解
    dY_j/dt = Db(X_t) Y_j + F_j(X_t), F_j=∇U_j.
对常数方向 bounded，对质量线性 forcing 由 true stationary moments 和 exponential contraction 控制，所有二矩有限。普通响应矩阵（不是 Dirichlet score Gram）
    C_ij = ∂_{η_j} E U_i = E F_i·Y_j.
stationary derivative of E Y_i·Y_j gives exact
    (C_ij+C_ji)/2 = E Y_i·[−Db_sym(X)] Y_j.
这是对真实不平衡稳态的普通 susceptibility 对称部。对任意实线性组合 F=Σv_j F_j,Y=Σv_jY_j，vᵀ C v ≥r E||Y||²>0，若 F 在 actual state 空间不恒零：若 Y=0 a.s.，tangent integral equation 强制 F=0 a.s.，而真实 invariant density 全支撑及 f 非零给 physical field/mass 独立，矛盾。因而 C_sym 严格正定，C 一般不对称，不要求 Onsager。特别 H response 正，2×2 非对称 Schur
    C_rr−C_rH C_Hr/C_HH = det C/C_HH >0,
因为 det C=det C_sym+(C_rH−C_Hr)²/4。故保持同一观测 U_H 的物理 field-compensation 后，−M 的 ordinary thermal response 严格正，不会被 field gauge 整体投掉。在 uniform f 对应 actual mean-H compensation；对 nonzero Fourier f 是独立同波数调制试验的数学响应，不是 uniform ξ calibration 的替代。与 ACTUAL_ACTIVE_PHYSICAL_RESPONSE_GRAM_ZH.md 不同，这里明确是 ordinary response（用 actual contraction），非 Dirichlet metric 自身的正定。

更一般的 nonperturbative 数值下界：stationary derivative of E[F(X)·Y]（F 线性/常数，Y 有限变差）
    E||F||² = −E[(L F+Db^T F)·Y],
故
    vᵀ C v ≥ r (E||F||²)²/E||L F+Db^T F||² .
分母真实物理漂移矩有限；适用上述真实 gradient field/mass。可配合实际 source-aware moment certificate，而不是从 A/B KL 比值反推 response。该 bound 不声称 R-uniform coercivity 或 nonzero off-diagonal p。

## 2. 所有 R3 原真实 Fourier mode 的 ordinary conjugate-field 下端
同一 normalized real f Fourier eigenfunction K，f 场幅和方向任意，取两个 stationary actual fields 相差 δ f。设 w=X2−X1, x=(X1+X2)/2, m=E<f,w>。由已证 actual Bernstein 与 quartic difference:
 δ m≥r A+κ B+γu C+u D/24，
A=E||w||²,B=E||∇w||²,C=E∫x²w²,D=E∫w⁴，κ=1−.8208/ε,γ=(1−ε)/2, ε∈(.8208,1).
将 actual stationary drift difference 对 f 配对（无 Gaussian/mean-field 替换）:
 δ = r m + E<∇f−2g f∇x,∇w> +(u/2)E∫(fx)(xw)+(u/24)E∫(fw)w².
对四项合并 Cauchy, δ²≤δ m [r+κ^−1 E||∇f−2g f∇x||²+u E||fx||²/(4γ)+u E||fw||²/24].
δ→0 actual contraction给 w→0，baseline μ translation invariant gives E∇X=0 and ∫f²=1, so
    1/[r+(K+4g² E||∇X||²)/κ+u E||X||²/(4γ)] ≤ χ_HH(f) ≤1/r.
对真实 original μ，原 g4 exact center和 same ε-density L² radius保护 Z=||X||²、gradient moment，得到 E Z≤4.37358222603,E||∇X||²≤118.35597378769（全123原 mode）。精确 Wick variance 独立核实 2Σ k-weight² s_k² + Z zero-mode correction。每个 K 使用固定 rational ε grid 上合法 bound 的最大值；这是数学费用非物理调参。
| physical K | strict numerical lower (outward display) |
|0|.04815|
|9|.0091065|
|18|.0056028|
|27|.0041169|
|36|.0032775|
|45|.0027330|
|54|.0023491|
|72|.0018413|
|81|.0016638|
上端全部1。特别原三条 camera shell 均有真实普通物理同模 field response 正下端。精确分数在 ORIGINAL_FIELD_RESPONSE_ALL_MODES.json。

## 3. 与真正 Gate D 的关系
原 R3 的 physical field/mass 归一化现可使用 actual ordinary response C (strict SPD symmetric part) 和 compensated thermal Schur，不再仅使用非可逆 Dirichlet surrogate。原 D3 真实隐藏投影已有正号但总流仍待付款；这项 theorem 提供 independent physical operator response 界，不推导 cross coefficient C_Hr 本身非零、p_R scale或 theta。R4−6 不保证同一 global contraction（sharp cutoff 变阶、实际 r 可能负）；不能将 R3 的定量下端外推临界极限。无采样、无确认、Gate D NOT PASS。
