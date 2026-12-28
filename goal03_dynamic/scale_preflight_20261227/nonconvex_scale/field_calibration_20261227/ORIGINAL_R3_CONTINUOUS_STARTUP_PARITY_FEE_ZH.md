# 原 H=0 R3 连续启动与真实稳态之间的 witness-specific parity fee
独立于 r≈1.452,H≈−2.30 校准盒。原真实 physical r=u=1,g=.02,H=0,D=1,K=9|k|²、五帧 h=.004。此处只针对**原 passive Gibbs 制备后改用 continuous active drift 的启动**；不能直接移植给原 MH .001。协作者原 stationary 条件区间见前页。未新采样、不打开确认/改变膜。

真实 L_g=L0+g B·∇，B=P|∇φ|² per unit g，μ 为真实原 passive Gibbs (g=0)，ρ_g true invariant active。此前 exact weighted Bernstein 使所有 λ∈[−g,g] 的真实 continuous drift globally contractive at r=1 (same u,r,K; H=0; active weaker). Thus actual P_s^λ converge with true moment/gradient bounds.

## 1. Exact weak startup identity, not using crude movie W2 at t=.048
对任意 fixed original movie statistic F, bounded or polynomial moments 合格，令 H_g(x)=E_g[F(Y0,...,Y4)|X0=x] for actual five-frame propagation. Original finite startup before first frame t0 has expectation μ P_t0^g H_g, steady ρ_g H_g. Since μ invariant for L0,
 d/ds μP_s^g H_g = μ L_g P_s^g H_g = g μ[B·∇P_s^g H_g].
True R3 contraction convergence gives exact difference
 **Δ_F(g,t0)=μP_t0^g H_g−ρ_g H_g=−g∫_(t0)^∞ μ[B·∇P_s^g H_g]ds.**
No latent endpoint KL, finite MH bias or full distribution TV substituted. Tail s→∞ can be bounded by true contraction; need witness-specific integrand sign/magnitude. Generic W2 from passive→active gives no useful small fee at original startup t0=.048, since e^−.048≈.953.

## 2. Actual A parity removes first-order startup discrepancy all witnesses with invariant physical readout
Physical involution R=global spin flip×half-period translation leaves original A camera invariant, exchanges +g/−g and preserves μ. For A test F, actual H_−g(Rx)=H_g(x), P conjugacy R, B odd under R. Hence paired identity:
 **Δ_A(g,t0)=−(g/2)∫_(t0)^∞ μ[B·∇(P_s^g H_g−P_s^−g H_−g)]ds.**
This is exact all fixed g, not a truncation. Both actual startup and steady A expectations are even in g. For any reversal-odd F they vanish in passive equilibrium g=0. Therefore the startup fee can be controlled by actual g² mixed response rather than paying a linear whole-field drift perturbation.
Using actual differentiability of finite-R semigroup and movie along the full λ∈[−g,g] segment:
 P_s^g H_g−P_s^−g H_−g=∫_−g^g ∂_λ(P_s^λ H_λ)dλ.
The physical parameter tangent from same Brownian paths solves U_t=∫₀ᵗ J_λ(t,u)B(X_u)du with true J norm≤e^{−(t-u)}. Differentiating wrt initial x gives D_xU_t with terms D²b·J·U and J·DB·J; true polynomial moments and actual contraction give weighted bounds decaying e^−t times (1+t), thus finite s-integral. Exact detector convolution bounds H derivative with respect to all path arguments, including actual λ-dependent four-gap propagation. Need tighter actual witness-dependent constants (and signs) to make this useful; cannot declare the g² fee small just because bare g=.02.

## 3. Why no transfer to KL or discrete MH by fiat
The identity is for actual original continuous finite-start vs continuous stationary **signed expectation** F, not their entire relative entropies. A lower from bounded F can subtract certified |Δ_F|; full movie upper needs own density/law correction. B has different R visibility and generally linear response, so cannot reuse A parity cancellation without proof. Original discrete MH acceptance/kernel also needs independent comparison (r-contraction not necessarily discrete; stationary π different). Original stationary I_A<I_B conditional evidence remains in its own row, startup and critical scale not settled.

This is extra exact structure to share with the original-branch collaborator, no physical acquisition and no threshold change. Gate D NOT PASS.
