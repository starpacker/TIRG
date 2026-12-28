# 有限物理 g 下的 bare 能量混合：真实偶被动 Gibbs 的严格逐模付款

这不是实际 active stationary law 的结果，而是 R3–R5 的 actual calibrated even passive Gibbs 比较（冻结实际 binary g、m；同读数模式、无新数据）。与 projected Cole–Hopf 恒等式合用，定量说明 microscopic p readout 的形状，不仅形式展开。

## 1. 有限 g 的 exact Gaussian Hermite 展开

在 ν_m，点方差 S=Σs_k。对非零 k 的 Y=P[(exp(gφ)−1)/g]，
 Y_k=e^(g²S/2) Σ_{n≥1} g^(n−1)/n! (:φ^n:)_k。
Fourier mode 各 Wick degree 精确正交：Eν|(:φ^n:)_k|²=n! (s^{*n})_k。保留 n1、n2、n3、n4 精确 rational convolution，其余 n≥5 用 ||s*s||∞=Σs²、正卷积质量 S^(n−2)、指数级数 tail。Gaussian Hilbert-valued OU hypercontractivity 允许 L4² bound = Σ3^n Var degree n。由已经严格证实的 true even Gibbs D2，得到实际 μ0 modal forward remainder L2 upper，不假定 μ0 Gaussian。

R5 三模 g 已包含实际校准：Y_k−X_k−g/2(φ²)_k 的 true μ0 L2 upper 分别 .0005384911、.0004630472、.0003786991；与 Gaussian quadratic 参考 .00435847、.00392446、.00325341 相比约11.6–12.4%。注意这些比例只是对 Gaussian leading 尺度，不是实际 leading 下界。

## 2. 真被动 μ0 的偶 readout 分量可严格分离

取 Gaussian 线性再归一 e^(−g²S/2)Y（非零 k，常数零模不参与）及 φ→−φ 的偶分量，则精确
 even Y^#_k = (g/2) (:φ²:)_k + Σ_{n≥4, even} g^(n−1)/n! (:φ^n:)_k。
其余 even terms 的真正 μ0 L2 用上述 HC 加正级数 tail（n≥4，保守含奇 n）。

为避免把 Gaussian energy norm 当真实下界，令 Z_k=(:φ²:)_k，v=Eν|Z|²=2(s*s)_k。由四个 Wick-quadratic vertices 的全部配对（两组 disconnected opposite-charge doubled edges及三个4-cycle），
 Varν(|Z|²)=v²+16[L_alt+2L_block]，
 L_alt=Σ_p s_p² s_{p+k}²， L_block=Σ_p s_p s_{p+k}² s_{p+2k}。
所有均为 exact rational finite sums。独立 toy 8-field Wick 配对 k1/2/3 与此 formula 逐项全等（3/3）。真实 μ0 的 E|Z|²≥v−CV*_Gaussian SD，R3–R5 全部 9/9 严格大于零。

|R|三模 higher-even norm / 真 leading quadratic norm 严格上界|
|--|--|
|3|1.53%, 1.30%, 1.48%|
|4|0.80%, 0.83%, 0.98%|
|5|1.35%, 1.21%, 1.30%|

R5 true leading even L2 下界 .00161433/.00180916/.00168142；higher even L2 upper 同为2.17355e−5。因此在真正相互作用的有限校准被动分布上，**微观精确坐标变换的偶 readout mixing 几乎完全由 quadratic 能量候选控制**，而不是 Gaussian 的形式展开或假定高阶小。方向可用反三角不等式严格排除全 even component 为零。

但这不是在 actual active steady state 的估计，更不是证明 fixed point ψ 为 spin-odd、ψ² 精确投影到 energy CFT operator。即使 microscopic mapping 的高阶余项小，重整化的 [φ²] 与其它 operators 可能混合，原转化坐标 Y 也可能有独立 even overlap；必须另外证明实际 RG amplitude 与尺度极限。不能从这9/9直接宣称 θA−θB 已证。

复算：cole_hopf_modal_readout_remainder.py、cole_hopf_even_energy_projection.py、cole_hopf_energy_cycle_fixture.py。全部是既有真实被动密度证书和精确代数。
