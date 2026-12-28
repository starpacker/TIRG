# 真实固定帧距条件流的 Gaussian-reference 有号密度演化
原真实连续 active steady R3，原 H=0、真实 h=.004，不改变任何 detector。为门内总流 T_D 的高 Hermite 剩余项提供一个不同于直接绝对 Cauchy 的精确界面。不是已付的定量尾或 Gate D。
记 μ=ργ、D=b+Q(X−m) 使用原比较 Gaussian γ；actual stationary current per density v=b−∇log μ。因此 Gaussian weighted flux **ρ v=Dρ−∇ρ**（真实 ∇ρ 在原 energy 证书下）。对 unit complex/real linear leg f=X_c，真正 forward P_t 和实际 μ-adjoint P_t^†，定义
    J_t=ρ(P_t f−P_t^† f)=ρ P_t f−P_t^{†γ}(ρf), J_0=0.
任意原中帧 detector phase gate g=E[χ(Y0)W_obs*|X0] 的完整实有号配对
    T_g(h)=Re E_γ[g J_h]/h（此处 g 是 covector，不再额外取共轭；Hilbert 内积写作 <bar g,J_h>）
（因为 m_h=(P_h−P_h^†)f/(2h)，真实 complex real inner product 2Re）。这正是原 h 不作短时替换。原 hard D3 complement g_out 的 Hermite 扩展可直接与 J_h 频带配对。

真实 stationary μ 的 product identity L^{†γ}(ρ u)=ρ L^†_μ u，反向与正向差2v·∇。因此局部正则/域截断下严格
    ∂_t J_t = L^{†γ} J_t + 2 (Dρ−∇ρ)·∇P_t f,
    J_h=2 ∫_0^h P_{h−t}^{†γ}[(Dρ−∇ρ)·∇P_t f] dt.
源也为 δ_γ[(ρ v) P_t f]（div_γ 约定为 1/γ div(γ·)，原 flux 无散）。这是同一个实际物理源/实际传播，不以 OU reference 代替 P_t。
在已证明的 original R3 contraction rate r=1，真实 ||∇P_t f||≤e^(−rt)||∇f||。但不能据此宣称 ||ρv||_(2,γ) 的精确小量；原 ∇ρ L²和 D·ρ 的高秩乘法各需付价，且源项带有有号 cancellation。适用已有原 Gaussian energy form Q=b+η H−V≥0, H=−L0, (L+L†γ)/2=−H+V：
    d||J_t||²/2 + (1−η)||H^(1/2)J_t||²
       ≤ b||J_t||² + 2 Re<J_t,(Dρ−∇ρ)·∇P_t f>.
这是 true signed density 的直接能量方程。若仅对右侧使用全局 H^-1 或 L² norm，最多得粗时间积分能量；不能把 integrated ∫||H^(1/2)J||² 误当 fixed endpoint norm。

实际 D3 高频尾目标：将 g_out 分为已构建的低阶 detector Laguerre source 与高秩 g_hi；需要付价
    |E_γ[g_hi J_h]|/h ≤ ||H^-1/2 g_hi||_γ ||H^1/2 Π_hi J_h||_γ /h.
第一个 factor 可用 exact detector coefficient 和 ν=harmonic eigenvalue sums 定价（类似已通过 M_D 的 hard gate high-rank certificate）。第二个 factor 是**实际有限时距 direction density**，不能拿原 stationary ρ 的 high-rank energy9.59347代替。上述 inhomogeneous equation 允许从 original 7959 constraints 的 physical current source 及真实 semigroup 传播推导源特异 endpoint 价格（例如低高耦合、Duhamel, dual propagation）。还需实际密度乘法和源正则性；现无足以证明 D3 总流的严格 endpoint bound。此方法论与已证 full signed projected dominance>54%、hard D3 projected C_D>2.65e−7 一致，不将二者冒充 T_D 或 S_D。
