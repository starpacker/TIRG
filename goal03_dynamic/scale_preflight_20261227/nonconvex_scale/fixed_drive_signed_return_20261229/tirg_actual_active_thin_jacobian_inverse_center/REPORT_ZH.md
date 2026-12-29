# 真主动薄外壳：平方场中心波动与瞬时 Jacobian inverse 均值的二阶抵消

直接使用 fn_field_actual_filter_retained_quartic 的真实 all-low-history active 后验 weighted positive quartic dissipation。在原已严格证明全球收缩的 sufficiently thin outer shell（原质量窗 r_R/R²≥−1 或足够 margin）内取 fixed Fourier width，n_H=O(R²)，保留 Λ≥cR²。原 full active law、φ=工程场、ψ=φ/√R，m=π H，δ_phys=(H−m)/√R，ψ_m=(L+m)/√R。π 是实际 full outside low history filter，非 passive 或 noisy B conditioned law。下文各范数按 finite-power p_B,J_B 前提，time kernel k_R 为原 R^-2 解析窗；不改仪器/帧距。

## 1. 真条件中心 square field 的 L² 空间能量

协作者 retained quartic proof (§3) 给
    ∫ k_R E[u² π∫(ψ_m² δ_phys²+δ_phys⁴)] ≤ C p_B² R^(-1+o(1)),
另一个真实 mark v 同样 J_B²；|uv| 权配对 Cauchy 给 p_B J_B。使用其 actual Carleson/first-threshold 论证、非线性中心 dissipation，不需要我方 weighted path W 错套条件 LSI。故精确
    f₀=ψ²−πψ²
       =2ψ_m δ_phys+(δ_phys²−π δ_phys²),
    π||f₀||₂²≤8π∫ψ_m² δ_phys²+2π∫δ_phys⁴,
从而
    **∫ k_R E[u² π||f₀||₂²] ≤ C p_B² R^(-1+o(1)).**
同样 |uv| 权为 p_B J_B R^-1+o。条件总场均值 ψ_m 不要求空间高矩；真 quartic dissipation 已直接控制其与中心高 fluctuation 的乘积。该结论针对**总场平方系数**，不是把 H-only mean m 与 L 可能的抵消误作分别有界。

因此任意 uniform bounded 实际 Fourier multiplier T（即使依赖 high 状态），中心双 transfer scalar |∫ e_{−q} f₀ T f₀|≤C||f₀||₂²，在真实同号 active history 下的 |uv| weighted fast absolute mean 获 p_B J_B R^-1+o。不需要独立 high random phase、passive LSI 或裁剪这个中心 pair。原 actual 条件均值 bar f=πψ²、本身主动 response 仍保留。

## 2. 真实 instantaneous active high Jacobian inverse

定义 actual normalized derivative B(φ)=R^-2 D_H b_H(L,H)，同一物理 active drive：
    B=−K_phys−r̃−(ũ/2)P_H M_(ψ²) P_H + g̃ T_(∇phys ψ),
T 为真实主动 gradient-product 的一次线性化，Fourier entry 系数为常数倍 p·q/R²（在原 cutoff 上绝对值统一有界）乘相应 ψ transfer mode。所有 B 的 symmetric part ≤−c I，故 invertible，||B^-1||op≤1/c，即使 B 非自伴。bar B=π B 也同样 coercive；它只把平方场换为 πψ²，active linear part 换为 ψ_m，不能称作被动 Hessian。
令 E=B−bar B。对固定宽度薄 outer H_R，利用 actual H×H 重叠≤CR²（更尖薄壳 lens ≤CR²/(1+|ell|) 亦可），逐 Fourier 行：
    R^-2 ||E||HS² ≤ C(||f₀||₂² +||δ_phys||₂²).
后一项来自线性 active derivative、coeff p·q/R² bound，逐 transfer 计数；不用未知 score Hessian。真实 central norm E u²π||δ_phys||₂² ≤p_B² R^-1+o，故
    ∫ k_R E[u² π R^-2||E||HS²]≤C p_B² R^-1+o.
固定给定低历史的 signed matrix test T、||T||op≤C。精确 inverse 差：
    B^-1−bar B^-1
      =−bar B^-1 E bar B^-1+bar B^-1 E B^-1 E bar B^-1.
**条件线性项严格消失**，π E=0（矩阵平均，不是 Gaussian 独立）。二阶矩阵迹用两个 E 的 Hilbert–Schmidt、三个 uniform inverse op：
    R^-2 |Tr[T(π B^-1−bar B^-1)]|
       ≤ C R^-2 π||E||HS².
所以积分后
    **∫ k_R E[|u v| R^-2 |Tr T(π B^-1−bar B^-1)|]
           ≤ C p_B J_B R^-1+o.**
单臂 squared mark 相同 p_B²。对不先 π 平均的随机逆 trace，条件误差的 weighted squared norm ≤C p_B²/R（用 resolvent 一次差与 rank O(R²)）。

这是实际 active instantaneous Jacobian inverse 的 thin-block 条件均值近似，不是从被动 Gibbs 转来的 covariance，也不是时间传播的完整 tangent inverse；真实 filter covariance 的 drift-gain 方程、nonlinear mean response、sharp broad interior dressed Schur 和 between histories 都不能用它替代。如果原 critical mass 未满足收缩窗或高块非薄壳，不得移用此估计。Gate D 未通过。无新增物理积分/确认。
