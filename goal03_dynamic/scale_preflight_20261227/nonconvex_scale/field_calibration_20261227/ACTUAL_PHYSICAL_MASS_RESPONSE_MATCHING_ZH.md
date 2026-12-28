# 物理 thermal direction 的非微扰标定：解决相机 sector 不足以识别 Wilson p 的问题
实际 stationary ρ，原物理 continuous Galerkin，观测 X fixed。参数可微处的真 stationary response，数学作用，不改变现有装置或采买实验。Agent 的 Gaussian source-only no-go 表明 B 的 time-even R-odd cubic sector 内，physical relative energy readout p 与 reversible cubic potential、field-dependent mobility 在完整时距上可有 exact coordinate Ward confounding。因此即使真实 B u/v sectors 非零，也不能用单一 camera statistic 唯一确定 p 的物理标度。需要由**独立物理参数的响应**固定 thermal/field operator 方向，而不是人为选取任意 readout。

## 1. 真 nonreversible stationary score of physical perturbation
设 L=Δ+b∇=−A+T, A=−ρ^-1 div(ρ∇) nonnegative symmetric, T=v·∇ anti-self-adjoint in L²ρ, L†=−A−T. 对 physical parameter η, drift derivative F=∂η b, true stationary score sη=∂η logρ_η (mean zero) 满足
 L† sη=ρ^-1 div(ρ F), or (A+T)sη=δ^-ρ F,
where δ^-ρ=−ρ^-1 div ρ. 假设相应 derivative/domain 或通过 localized variational response 合法化，不以 passive identity 代替 true active steady。

对真实质量空间 modulation (eta f(x))，drift F_r=−P(fφ)=−∇ M_f, M_f=½∫ f φ² (centered under actual law)。真实局部均匀/空间 conjugate field modulation F_H=P f=∇ X_f。于是 exact
 s_r=−(A+T)^−1 A M_f = −M_f+(A+T)^−1 T M_f,
 s_H=(A+T)^−1 A X_f = X_f−(A+T)^−1 T X_f.
在真实 equilibrium T=0 时恢复 thermodynamic operator inserts；真实 finite g 的 physical energy score 必须支付 nonreversible inverse correction，不能只认 bare φ² 或纯 coordinate. 这也是原 mass calibration response 可以被 actual operator proof 控制的明确公式，而非额外调参实验。

## 2. Gauge-invariant 物理标定矩阵与真实 field-compensation
对 fixed physical observables X_k (spin-like) 与 E_k (energy candidate)，定义真 static susceptibility (C_{ij}(k)=∂_{eta_j}langle O_i(k)angle=langle O_i s_j(-k)angle), j=(r,H)；mean/center terms 原样保留。若原 uniform zero-mode calibration h(r) 保持，且 C_XH(0) 非零，则真正经过 calibration 的 mass→spin response:
 **C^cal_Xr(k)=C_Xr(k)−[C_XH(k)/C_XH(0)] C_Xr(0)**.
该 Schur complement 是可辨识 physical probe，参数是实际质量/场，观测物理 X 不变；纯坐标 Ward simultaneous change 不改变此 response。与早先 Gaussian exact D_R(k)>0 一致，真实 interacting 尚待 actual inverse/sign 和 scaling。它不要求额外相机；如果后续确需真实 parameter modulation acquisition，须先批准并独立预注册。当前仅作数学 response target。

重要：直接把 actual field score s_H 定义为 canonical Ising spin 并 orthogonalize s_r，可能把所求 physical mixing 本身投掉；canonical scaling operators 须由真实 fixed-point relevant operator basis（thermal/magnetic eigenvectors）独立定义。C^cal 是 gauge-controlled physical observable diagnostic，不自动等同 p_R。

## 3. 与 observable u/v/w group sectors 的配合
在原 B 已严格证 static parity u sector 非零、short-gap odd arrow v 非零；但同一 B neutral triad 的纯相机 time-even u 不能唯一隔离 energy p（coordinate Ward 与 reversible potential+mobility confounding）。应结合上述实际 mass/field response 以及 actual dynamic mobility/noise perturbation direction，固定 physical thermal/spin representative，再测 true even-arrow mixed two-jet 的非零 projection。实际 nonperturbative parity rectangle 提供 full movie exact definition，但其 normalized p coordinate 不是 RG scaling amplitude。需要真正 physical calibration/strong inverse and uniform limits，不能据此宣称 θ 或 Gate D。
