# 实际高 pair 条件均值对低场的统一响应界：保留中心及协方差抵消

延续 tirg_actual_high_pair_conditional_concentration 的真实条件 Gibbs。物理 ψ=X/√R，V=R³；给定低补集 L 的 safe high block Hessian≥cV。f=ψ²，f₀=f−E_H f，T 为有界固定 Fourier 乘子（可带安全域几何与 kinetic 路径权，不依赖被积分高场）；C_δ=∫ e^(-iδx) f₀ T f₀，g(L)=E_H C_δ。上页已得到真实 Var_H(C_δ)≤C/V(E_H ∫ψ⁴+E_H ∫ψ²)。以下处理先前留下的**条件均值对低模式变化的敏感性**，而不是再次证明 random fluctuation。

## 1. 物理低方向的精确条件响应

令 ζ 为固定实低 Fourier 方向的物理场剖面，||ζ||∞ 有界（例如任何原固定个数低 Fourier 腿的单位物理扰动）。在条件低场 L→L+εζ，固定高坐标微分 ψ 时 δψ=ζ。对条件期望求导：
    ∂_ζ g = E_H(∂_ζ C_δ) − Cov_H(C_δ, ∂_ζ U_phys).
这里条件 Gibbs 势 U_phys 含体积因子 V。对 f₀ 微分中的 ∂_ζ E_H f 是**给定低场的确定函数**；在 ∂C 的期望里它与 T f₀ 或 f₀ 配对恰为零。因而若 T 不随 L 变化，
    E_H∂_ζ C_δ
     = 2E_H ∫ ψ ζ [e^(-iδx)T f₀ + T^transpose(e^(-iδx)f₀)].
若 T=L 依赖，但 ∂_ζ T 的 L² operator norm 有界，仅额外 E_H ∫ e^(-iδx) f₀ (∂_ζ T) f₀。不能用这一项来忽略 high-dependent inverse derivative。

由 E_H f₀=0，确定 m=E_H ψ 在上述两项亦恰消失；保留中心 ξ=ψ−m。即便只取完整 ψ 绝对界，Cauchy 和 T L² 范给
    |E_H ∂_ζ C_δ| ≤ C||ζ||∞ (E_H∫ψ²)^1/2 (E_H∫ψ⁴)^1/2.
不存在 d bar f / dL 的额外大系数。

## 2. 真实 Gibbs score covariance 的体积因子抵消

原物理 quartic 势中，低方向能量导数的高梯度
    D_H ∂_ζ U_phys = V (ũ/2) Π_H(ψ² ζ).
动力学裸 kinetic/质量是 Fourier 对角，低-高正交，因此不贡献这一步（原零场）。ũ=O(1)。于是
    ||D_H ∂_ζ U_phys||² ≤ C V² ||ζ||∞²∫ψ⁴.
应用真实 high conditional BL，
    Var_H(∂_ζ U_phys) ≤ C V ||ζ||∞² E_H∫ψ⁴.
与上页实际 Var_H(C_δ)≤C/V (m₄+m₂) 相乘，体积 V 恰抵消：
    |Cov_H(C_δ,∂_ζ U_phys)| ≤ C||ζ||∞ sqrt(m₄(m₄+m₂)),
    m_j=E_H∫|ψ|^j.
综合得
    **|∂_ζ g(L)| ≤ C ||ζ||∞ (m₄+m₂)**
对所有真实条件低场成立，常数与 R、低差频 δ、具体硬 mask 无关，只依赖安全凸性与乘子界。若沿低场路径积分，需保留该路径上真实 m₄+m₂ 的界。对于直接 engineering X_l 微分的单个 Fourier 方向，ψ=X/√R 额外得 R^-1/2。这不是将 R 等同独立物理相关长度。

## 3. 为什么这是对尖锐高差频的实质改进

Agent3 相对 mask 反例中，两个高 Fourier 谐波可导致固定 beat 频率的完全不消失内部反馈。这里对**实际被动热中心 pair 的条件均值**给真实有界低场响应，且对随机部分已有 O(R^-3/2) 标准差。这排除了把热 pair 的条件均值变化从裸体积 V 或 V^1/2 直接当成放大；需要 follow actual slow field.

先前精确反号选择规则仍成立：被动零场 g(L) 偶，对 L=0 的整低场反号 fixed point，一阶导数为零（低场全部为零，而非任意背景只把一条腿置零）。但不能从统一一阶导数和偶性宣称一致二阶界或局域 energy operator mixing；需实际二阶 response 或 operator relation。因此当前未证明 p_B 的 Δ_E−Δσ、没有排除另一个偶非局域源。全随机 broad inverse 的低场 Fréchet derivative 与 fixed-drive 非Gibbs 条件修正尚独立未付。Gate D 未通过。无数据、确认集或新物理预算。
