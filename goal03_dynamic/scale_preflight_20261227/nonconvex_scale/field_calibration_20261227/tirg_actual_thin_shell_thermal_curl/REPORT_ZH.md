# 真非高斯安全薄壳的 thermal curl 边界：clamped instant antisym 领项严格消失

上一份 low/high primitive 对接表明：leading conditional instantaneous anti Schur 正比 thermal mean curl，若实际 high thermal mean 对低场二阶响应是完全对称 tensor，则局域领项完全抵消。现在在原 physical normalized **真实 quartic 条件 Gibbs、低背景 x=0、固定低外部波矢**下直接证明这一 tensor 的对称 leading，并给出实际正幂相对余项。不是 Gaussian dynamics 或只靠两点对角方差。

## 1. 真薄壳 quadratic susceptibility 的 leading 统一

设 V=R³, ψ=y/√R, safe H outer thin band with n=N_H/V, A=K′+r̃ on H, ||A−aI||≤δ_K, a≥c0>0 uniformly, δ_K≈n for mesoscopic thin outer shell (lattice boundary error O(R^-1)). μ_H=exact exp[−V U] conditional x=0, U=½ψ A ψ+ũ∫ψ⁴/24, ũ bounded positive. For fixed integer external a_index (distinguish a stiffness scalar), denote M_i=P_H e_i P_H, Z_i=∫ e_i ψ², C_i=∫e_i ψ³, E_i=.5 Z_i. Complex notation bilinear with conjugated neutral charge; equivalent real sin/cos. True conditional subGaussian field at each spatial point: all fixed moments ψ(s) and M_iψ(s) have scale O(n^{1/2}) by strong convexity, finite Fourier projection norm and zero mean.

Let w_i be true Witten Poisson transport ∇(−L_phys^ν)^−1 Z_i, so
 D_1 w_i=2 M_i ψ, D_1=−L_phys^ν+U_HH≥c0;
 V Cov(Z_i,Z_{−i})=E〈w_i,2 M_{−i}ψ〉.
Trial w_i^0=a^{-1} M_iψ. Exact
 D_1(M_iψ)=(M_i A + A M_i)ψ+(ũ/6)M_i P_Hψ³+(ũ/2)P_H(ψ² M_iψ).
Linear source error ||(M_i(A−a)+(A−a)M_i)ψ||₂≤C δ_K √n. Quartic source error ≤C n^{3/2}: first via E∫ψ⁶≤C n³, second via E∫ψ⁴|M_iψ|²≤C n³ from actual subGaussian point moments. Hence spectral coercivity
 ||w_i−w_i^0||_{L²(μ)}≤C(δ_K+n)√n.
Then
 V Cov(Z_i,Z_{−i})=(2/a)E||M_iψ||² + O[(δ_K+n)n].
Fixed low shift crosses at most O_i(R²) retained modes at sharp shell boundaries; true conditional translation gives diagonal Fourier cov, each ≤1/(c0 V), so E||M_iψ||²=E Z_0+O_i(R^-1). Consequently
 **V Cov(Z_i,Z_{−i})=(2/a)E Z_0+O_i(n²+R^-1)** 
for δ_K=O(n+R^-1). This is not merely an upper bound: prior true IBP per-mode lower implies EZ_0≈n. Nonneutral covariance exactly zero.

## 2. Actual thermal mean second derivative, signed leading

Define for arbitrary low x near0 (only derivatives at0 used), W_i(x)=E_{μ_H|x} E_i(ψ), E_i=.5 Z_i^HH depends solely high field. True U(x,y)=½ full quadratic+ũ∫(x+ψ)⁴/24. At x=0 high even, ∂_j W_i=−V Cov(E_i,ũ C_j/6)=0. For exact second derivative:
 ∂_{jk} W_i|₀ =−V Cov(E_i,U_{jk})+V² cum(E_i,U_j,U_k),
 U_j|₀=ũ C_j/6, U_{jk}|₀=const+ũ Z_{j+k}/2.
Thus for fixed neutral i+j+k=0,
 ∂_{jk} W_i|₀=−(ũ/4)V Cov(Z_i,Z_{-i})+(ũ²/72)V² cum(Z_i,C_j,C_k).
True thin shell Witten/Schatten cumulant bound already proved for quadratic/cubic/cubic at x=0; via Hess source, E field subGaussian, Y_{quad}~sqrt n, Y_cubic~n, X_quad~n, trace norms as previous, obtains V²cum(Z_i,C_j,C_k)=O(n²) uniformly fixed charges. Insert §1:
 **∂_{jk} W_i|₀=−(ũ/(2a))E Z_0+O_{i,j,k}(n²+R^-1)**, nonneutral tensor exactly zero.
Leading is a single scalar for all permutations of neutral external charges, hence actual local vector gradient of a cubic scalar at this order. The thermal mean conditional curl derivative obeys
 **∂_k(∂_i W_j−∂_j W_i)|₀=O(n²+R^-1)**.
No approximation of actual interacting Gibbs by Gaussian; only coercive Witten linear trial with explicit true interaction error. With mesoscopic shell thickness n≈R^-1/2, both residual terms O(R^-1), leading ≈R^-1/2, yields relative R^-1/2 suppression of exact instantaneous thermal curl slope. This is not a claim for all finite low amplitudes (higher derivatives can contribute), nor entire active fixed movie.

## 3. Connection to high/low Hodge

Via prior exact passive clamped instant cross identity, C_ij−C_ji equals conditional thermal curl; hence its linear-in-low-background slope has no order-n antisymmetric part at fixed external charges. This directly proves the leading localized thin-shell physical high–low multiplication block is instantaneous reversible in this limited sense, rather than merely proposing cancellation. Wide high transfer remainder, repeated shell integration with effective nonlocal interactions, full Q vs L_H and real active conditioned G, other pure J² contributions remain. Summing n² over all shells is not authorized without proving bootstrap closure. Original fixed h and actual drive untouched; no new integrations. Gate D remains open.
