# 真物理非高斯 thin-shell 的 slow-background effective free energy：局域 log 项与真实误差

同 previous nonzero bounded slow low x, safe H outer shell N_H/V=n, V=R³, A=aI+O(δ_K), a>c0, 0<u_min≤ũ≤u_max (original 1/3); 3L below inner radius, ||x||∞≤M. 真实 conditional potential expansion U_x(y)=U(x,0)+½〈y,A_x y〉+V_pert, A_x=A+(ũ/2)P_H M_{x²}P_H, V_pert=(ũ/6)∫ x y³+(ũ/24)∫ y⁴. P_H x³=0 exactly. This is static mathematics of physical actual passive model, not active dynamics or altered simulation.

## 1. Real interaction partition correction O(n²), not just absolute cubic O(n^{3/2})

Define t∈[0,1] conditional laws μ_t proportional to exp[-V(½ y A_x y+t V_pert)]. For each t Hess≥c0 since local Hess cubic+quartic plus base:
 A+(ũ/2)P_H[(1−t)x²+t(x+y)²]P_H ≥c0.
Same minimizer y=0. Couple actual Y_t stationary μ_t to Gaussian Z stationary μ_0 with synchronous noise (t denotes interpolation, not evolution time). Drift perturbation from μ0 at Z is t b_x(Z). Strong monotonicity and quartic term t:
 E||Y_t−Z||²+t c E||Y_t−Z||₄⁴≤C_M t² n².
Hence E||Y_t||₄⁴≤C_M n² for all t (at t=0 exactly Gaussian). Difference of cubic expectation relative γ:
 |E∫x(Y_t³−Z³)| ≤C_M (E||Y_t−Z||²)^.5 (E∫(|Y_t|²+|Z|²)^2)^.5 ≤C_M t n².
Gaussian odd cubic expectation zero by centered law. So |E_{μ_t} V_pert|≤C_M n², uniformly. Exact derivative of log partition
 −V^-1 log(Z_1/Z_0)=∫₀¹ E_{μ_t} V_pert dt=O_M(n²).
This gives controlled actual interaction error even at bounded nonzero x; no Gaussian claim for full dynamics.

## 2. Logdet locality at slow spatial x

For f_x=a+(ũ/2)x², set f_θ=a+θ(ũ/2)x², θ∈[0,1], A_θ=P_H M_{f_θ}P_H+(A−aI). Uniform positive and bounded. Exact
 d/dθ (1/(2V) logdet A_θ)=(1/(2V))Tr[A_θ^-1 P_H (ũ x²/2) P_H].
From previous inverse identity, normalized trace error replacing A^-1 with P_H M_{1/f_θ}P_H ≤C_M(nδ_K+L/R) (rank of P_H M_f Q_H only boundary thickness O(L), operator bounded; same for derivative). Multiply by bounded ∂θ f and use one boundary trace replacement gives
 =(n/2)∫ (∂θ f_θ)/f_θ+O_M(nδ_K+L/R).
Integrate θ. Thus actual exact marginal, up to x-independent constant:
 **U_eff(x)−U_eff(0)=U(x,0)−U(0,0)+(n/2)∫ log[1+ũ x(r)²/(2a)] dr+O_M(n²+nδ_K+L/R).**
This is a localized slow-background Wilson correction for actual interacting safe thin shell, with explicit discarded boundary and interaction errors. In one shell at fixed L, n≈R^-1/2 yields value relative O(R^-1/2), not entire thermal curl derivative rate.

## 3. Actual derivative estimates in fixed low directions

True derivative F_j projection: the x² y term vanishes by slow support; remaining high correction:
 ∂_j U_eff−∂_j U(x,0)
 = (ũ/2)Eν∫ e_j x y²+(ũ/6)Eν∫ e_j y³.
Gaussian derivative is only first term with Z. True coupling differences give quadratic error O(n^{3/2}), cubic expectation O(n²), plus Gaussian trace shift nδ_K+L/R. Therefore the **C¹** error of local log term is O_M(n^{3/2}+nδ_K+L/R) uniformly fixed low directions.

For second derivative, use actual stationary tangent Y_k from previous report: ||Y_k−Z_k||_{L²}≤C n√logR, ||Y_k||₂=O(√n). True derivative of high correction contains
 (ũ/2) E∫ e_j e_k Y² + ũ E∫ e_j x Y Y_k + (ũ/2) E∫ e_j Y² Y_k.
Compare first two to Gaussian via coupling L² (bounded x,e_j), error O(n^{3/2}√logR). Third magnitude ≤C(E∫Y⁴)^.5(E||Y_k||²)^.5=O(n^{3/2}). This is an actual **C²** price of local effective correction O_M(n^{3/2}√logR+nδ_K+L/R) for fixed slow directions. It agrees with direct thermal curl derivative estimate, and explicitly retains actual nonlinear high terms. A derivative of the Gaussian trace approximation in fixed directions costs same rank/stiffness because ∂f smooth finite Fourier support and inverse norms bounded.

## 4. Scientific limits

The local log leading is a scalar potential, so its effective instantaneous force is conservative; this supports cancellation of the passive static leading HL curl under exact support matching. It does not prove dynamic elimination, actual stationary current projection or true active (Jp) scaling. x may include all low modes only if bounded slow (P_H x³=0), which actual full field conditioning generally violates. If one iterates, U_eff gains nonlocal residual and higher local powers: must prove smooth derivative closure and cumulative shell error in physical trajectory before summing; cannot reapply original quartic proof to U_eff by default. Original Gate D contains pure J² competition and full fixed h; this result does not discharge those conditions. Zero new physical integrations.
