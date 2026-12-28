# K_* 次幂问题：同预算真实电影的有号 characteristic 接口
用户当前核心为固定驱动 3D 临界族 K_*²/(1+B_*)=ξ^{o(1)}。协作者 strongest-local-event 分箱 theorem 和本分支 angular quotient 给了真实可见方向的有限分辨率约化。以下给一个更适合实际 semigroup/Duhamel 的光滑接口，仍明确 tail 与物理系数缺口，不声称通过 Gate D。

## 1. Gaussian detector 下真实方向的 Fourier 带限
每个 scale ξ，将原实际30维五帧 latent detector-signal Z 白化到独立单位 Gaussian 噪声单位，实际 λ=±1 是方向标签或物理驱动标签或其乘积，等先验。定义 latent symmetric probability μ_Z 与 signed subprobability σ_Z(B)=E[λ 1_{Z∈B}]。真实 noisy density m=γ*μ_Z, d=γ*σ_Z, posterior s=d/m, H=∫d²/m。这里 σ_Z 是有限 observable coordinates 的真实 signed measure，不是全场路径不可逆性；噪声 kernel 不变。
确切 hat d(ω)=e^{-||ω||²/2}hatσ_Z(ω)（real unit Gaussian convention），|hatσ_Z|≤1。Plancherel gives
 ∫|d|²=(2π)^−30 ∫e^{−||ω||²}|hatσ_Z(ω)|² dω.
对 fixed/slowly growing core |y|≤L, m(y)≥(2π)^−15 exp[−||y||²−E||Z||²] by Jensen; m≤(2π)^−15 global。若同预算归一 latent second moment uniformly bounded、L²=o(log ξ) 则 m_core^-1≤ξ^{o(1)}。更一般真实可核验下端即可，不把 subpower moment 直接塞进指数。对任意 polynomial target ξ^{-p}，选择 Ω=sqrt(c log ξ), c>p+1，Gaussian Fourier tail ∫_{||ω||>Ω} e^{−||ω||²} ≤polylog ξ ·ξ^{-c}. 因此
 H_core≤ξ^{o(1)}[polylog volume ·sup_{||ω||≤Ω}|hatσ_Z(ω)|²+ξ^{-c}],
且 H≥常数 ×∫e^{−||ω||²}|hatσ_Z|² globally。Core outside posterior tail H_out 必须另证小于目标量级；固定 D3 质量接近1仍不能保证信息尾小。此处与协作分箱定理互补：characteristic factors 是有统一 derivative envelope 的真实光滑 tests，而不是越来越尖锐的箱示性函数。
对于任意真实 ω，
 H≥|E[λ exp(iω·Y)]|²=e^{−||ω||²}|hatσ_Z(ω)|²,
由 conditional posterior Cauchy 即得。因此必要下界可用一个固定低频 characteristic 或独立已付二矩的 phase witness，不要求一个多项式代表所有方向；增长 Ω 的 lower 还要实际付 detector damping。

## 2. 为什么这是实际物理/semigroup可用的接口
hatσ_Z(ω) 是真实五帧 product characteristic expectation 的前后差或驱动奇偶差。按原五帧乘法 M_j(x)=exp(iω_j·C x /noise) ，|∇^k M_j|≤O(||ω_j C/noise||^k)。固定维数且 Ω∼sqrt(log ξ)、同尺度物理单位的 readout normalization 合格时，每个固定阶 derivative 只引入 polylog 可见 test cost，不因锐边箱产生额外固定幂。真实 L 与 L† 的逐 gap telescope / previous parity-mixing Duhamel exact identity 直接适用于这种乘积。若在实际原 B、A、驱动符号标签上分别证明：
   sup_{||ω||≤Ω} |hatσ_A(ω)| ≤ |p_R J_R| ξ^{o(1)},
   至少一个实际可见 bounded test in A ≥ |p_R J_R| ξ^{-o(1)},
   B direction and static drive 两项相应上下界为 |J_R| 与 |p_R| 的次幂精度，
并对三种真实 posterior tail 分别付费，便得到 H_A/(p_R²H_B)=ξ^{o(1)}，进而在独立 physical p_R matching 与 KL/H tail 换算后导出指数差。
这里 p_R 必须由独立物理 energy/mass-field response 与归一化确定，不能用 H_A/H_B 定义。上面不是新 gate 或证明：难点仍在实际 signed parity-mixing 源对全部这些光滑 tests 的 uniform bounded overlap/排除其他 slow operators，以及 posterior tail。有限R的普通物理 response、73.81% 全域有号投影、D3 projected sign 都不能自动给该上界。
