# 真实物理 high pressure shell stability：bounded even quadratic sources 也成立

继承 REPORT_ZH.md，physical normalization V=R³，ũ bounded，任意真实 quadratic precision A 在 high finite-dimensional subspace H 上满足 cI≤A≤CI。它不必 translation diagonal；可包含 fixed low Fourier quadratic modulations（Z_a/O_a 的实余弦、正弦 probe），只要求在小数学 parameter box 内 safe gap。H=I⊕B，B rank b=O(R²)。比较删除 B 后的实际 Gibbs pressure（不变动原物理 protocol）。

拆 A=diag(A_II,A_BB)+C_cross，rank(C_cross)≤2b，norm≤constant。Aθ=block_diag+θ C_cross 是两个 safe positive matrices 的凸组合。真 even quartic Gibbs with Uθ=〈ψ,Aθψ〉/2+ũ∫ψ⁴/24 的 mean zero、covariance≤(cV)^−1 I (true BL)。normalized pressure derivative

    |∂θ p|=½|E〈ψ,C_cross ψ〉|
           ≤ (2 c V)^−1 Tr|C_cross|
           ≤ O(b/V).

故先用纯数学 cross interpolation 去掉 quadratic off-diagonal block，代价 O(b/V)。在 block diagonal 后 Gaussian reference factorizes I⊕B，即便 block 内 quadratic 非 diagonal。B 的 Gaussian point variance ≤b/(cV)（原实 Fourier boundary projector 对角 density≤常数 b；若一般子空间无此 bound 则另需控制）。Prékopa upper 和 Jensen lower 仍适用，不要求实际 I 分布 translation-invariant，E∫ψ_I²≤N_I/(cV)。B Gaussian determinant log κ_i 有界，忽略同样 mass-independent logV normalization。故完整 true interacting pressure difference uniformly

    |p_H(θ,η)−p_I(θ,η)| ≤ C b/V

对一整个 safe bounded even quadratic probe parameter box。在该数学 parameter box 的 Lipschitz first derivatives，由 true BL 对任何 bounded quadratic F_A=½〈ψ,A_probe ψ〉, Var≤C/V，故沿每个固定 probe 的 pressure first derivative 差 O(sqrt(b/V))。对 mixed susceptibility source A₁,A₂，

    ∂₁∂₂ p = −V Cov(F_A1,F_A2).

因 pressure difference uniform，对 smooth compact two-parameter test ϕ，

    |∫ϕ V[Cov_H(F_A1,F_A2)−Cov_I(F_A1,F_A2)]|
       ≤ (C b/V) ∫|∂₁∂₂ϕ|.

这是**真实 physical even quadratic susceptibility 的参数平均稳定性**，包括 mass 与 kinetic 复合源的 probe。不是指定 physical zero probe 的 pointwise susceptibility stability（需第三 cumulant/equicontinuity）。不是实际 HS vector Poisson boundary energy proof；不能从 pressure interpolation 自动推断移位算子与 projected nonlinear Hessian 交换。完整 locality 与 Gate D 仍 open；无新增物理采样。
