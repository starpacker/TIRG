# 实际 sharp Fourier Galerkin 模型不能直接用 scalar comparison principle 支付 field susceptibility
真实 active finite Galerkin R3–R6 保留，固定 u,g,r,H。positive Dirichlet response Gram 已可严格证明，但真实 mean compensation 的 denominator m_H=∂_H E X0 仍是普通静态 susceptibility，不可直接从该 Gram 得 sign。下面排除一种常见误证（不模拟、不买数据）：full local scalar reaction diffusion 常有 order-preserving coupling，而本项目的实际 sharp Fourier projector 不保此 pointwise order。

取整数 Fourier k 使 2|k|≤R<3|k|。真实尺度可分别用 R3 k=(1,1,0), R4 k=(1,1,1), R5 k=(2,0,0), R6 k=(2,1,0)。两个确定性初始场 φ=λ(1−cos k·x)≥0 与 ψ=0，均落入真实 Galerkin，x=0 处相等。使用真实同噪声 coupling 的 drift difference（故 noise 与 H 抵消）。
 - quadratic linear mass 在相等点差0, diffusion contribution =K_k λ>0.
 - active |∇φ|² 只有 0,±2k modes，已全部保留，其 value at x=0 为0.
 - quartic restoring force 的 cubic projection：
 (1−cos θ)^3=5/2−(15/4)cos θ+(3/2)cos 2θ−(1/4)cos3θ.
 真实 projector 丢弃 ±3k，故 P_R φ³(0)=λ³/4 >0，真实 drift −u/6 P_R φ³ 在相等点的差为−u λ³/24.
于是
 **∂_t(φ−ψ)(0)|0=K_k λ−u λ³/24 <0** 对 λ²>24K_k/u.
即使两个初态处处有序，实际 projected drift 仍把它们短时推向违反 order 的方向；未修改模型或用别的 cutoff。由于噪声差在 common-noise coupling 中抵消，此 pointwise tangent obstruction 同样排除直接的 scalar comparison argument。它不是实际 steady mean susceptibility 为负的反例，也不影响已得 actual Dirichlet Gram positive definite；只是说明独立 physical calibration denominator 需要实际 response bound，而非套用 local PDE monotonicity。Gate D 未通过。
