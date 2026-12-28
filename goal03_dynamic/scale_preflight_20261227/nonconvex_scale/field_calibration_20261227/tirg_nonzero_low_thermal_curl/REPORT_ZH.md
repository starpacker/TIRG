# 真相互作用薄壳在非零有界慢 low 背景的 thermal mean curl：同步凸耦合 + 真 stationary tangent

改进上一份只在 x=0 的实际非高斯 thin-shell thermal leading symmetry。固定 safe H outer thin shell N_H/V=n，A=K′+r̃=a I+O(δ_K),a≥c0>0, V=R³,ũ bounded positive。Low background x is real bandlimited |k|≤L, 3L below high inner edge, ||x||∞≤M fixed, all tested low derivatives e_i,e_j fixed normalized bounded and inside same low band. **不是原全 low complement arbitrary field**：仅慢、有界 clamped background；对 real full low 需要新的 coupling without x³ projection. 原物理 cutoff/driving unchanged.

## 1. 真条件与 x-dependent Gaussian comparator：同步误差小于 n

ν_x exact high Gibbs, U_x(y)=½〈y,A y〉+ũ/24∫(x+y)^4 (subtract constants). P_H x³=0 by support. Gaussian comparison γ_x has positive stiffness
 A_x=A+(ũ/2)P_H M_{x²}P_H≥c0.
True drift −A_xy−b_x(y), b_x=(ũ/2)P_H(x y²)+(ũ/6)P_H y³. True full Hessian ≥c0; both minimizer y=0. Compare *actual stationary* Y~ν_x and Z~γ_x using synchronous high diffusion noise amplitude √(2/V), pullback stationary contraction. This is mathematical coupling only (no simulations). Gaussian Z pointwise covariance ≤n/c0 so all fixed moment scale √n and
 Eγ||b_x(Z)||²≤C_M n².
Strong monotonicity plus exact quartic inequality (p−q)(p³−q³)≥(p−q)^4/4 gives
 〈Y−Z,∇U_x(Y)−∇U_x(Z)〉≥c0||Y−Z||²+(ũ/24)∫(Y−Z)^4.
Stationary difference energy & Young:
 **E||Y−Z||²+E||Y−Z||₄⁴≤C_M n².**
In particular Eν||Y||²=O(n), Eν||Y||₄⁴=O(n²), and
 |Eν E_i−Eγ E_i|≤C_M n^{3/2}.
No pointwise mean bound or Wick for true Y. For tangent product we need only coarse higher integrated Q4 powers, obtained as follows. True high energy difference ᵌ=U_x(y)−U_x(0)≥c||y||²+c ũ∫y⁴ since expansion has x³y integral zero and 6x²y²+4xy³+y⁴≥y⁴/3. Convex min0 ⇒ y·∇(V ᵌ)≥V ᵌ. Gibbs radial IBP recursion E[(y·∇F)F^{m−1}]=N_H E F^{m−1}+(m−1)E[(y·∇F)F^{m−2}] for F=Vᵌ, so Eᵌ^m≤C_m n^m. Thus Eν Q4(y)^m≤C_m n^m (coarse, sufficient for below); finite-R tails justify stationary tests.

## 2. Exact conditional mean derivatives by coupled stationary tangents

Fix normalized real low direction e_j. True stationary pullback derivative Y_j and Gaussian Z_j solve stable variational ODE:
 dY_j/dt=−H_x(Y)Y_j−∂_j∇_H U(x,Y), with H_x(Y)≥c0.
 dZ_j/dt=−A_x Z_j−A'_j Z, A'_j=ũ P_H M_{x e_j}P_H, bounded.
Since P_H x² e_j=0 by 3L support, true forcing 
 ∂_j∇_H U=A'_j Y+(ũ/2)P_H(e_j Y²).
Gaussian Z_j linear stationary Gaussian in X initial-noise history. Cov op ≤C_M/V: its integral kernel e^{-tA_x} A'_j acting on Z has L² operator stable c0; for any vector w, Minkowski second moment ≤C/√V ||w||. Hence pointwise scale √n. On O(R³) deterministic grid of spacing c/R (Bernstein sup-control), Gaussian tail union bound yields
 (E||Z_j||∞^4)^{1/2}≤C_M n log(2R).
The true tangent, mean and coupling differentiability can be justified by finite-R smooth coefficients, global strong Hessian and polynomial moments, writing pullback integral of stable derivative flow, then convergence/differentiation. Constants depend M,c0,ũ and bounded e_j but not R. No active stationary density tangent is invoked here.

Difference K_j=Y_j−Z_j obeys
 dK_j/dt=−H_x(Y)K_j−(H_x(Y)−A_x) Z_j−A'_j (Y−Z)−(ũ/2)P_H(e_j Y²).
H_x(Y)−A_x=ũ P_H M_{xY+Y²/2}P_H. Bound actual expected squared product:
 E||x Y Z_j||²≤M² (E||Y||₂⁴)^.5 (E||Z_j||∞⁴)^.5≤C_M n² log(2R);
 E||Y² Z_j||²≤(E Q4(Y)²)^.5 (E||Z_j||∞⁴)^.5≤C_M n² log(2R),
using coarse Gibbs energy moments from §1. The other two forcing squares O(n²) by improved synchronous Q4 bound and difference L². Strong tangent stability yields
 **E||Y_j−Z_j||²≤C_M n² log(2R)**.
E||Y_j||²≤C_M n. E_i(y)=.5〈y,M_i y〉. Derivatives by actual stationary differentiability:
 ∂_j W_i^ν=E〈M_i Y,Y_j〉, ∂_j W_i^γ=E〈M_i Z,Z_j〉.
By synchronous Cauchy,
 **|∂_j W_i^ν−∂_j W_i^γ|≤C_M n^{3/2}√log(2R).**
This is actual true **nonzero low background** derivative comparison, not merely small difference in mean and unjustified derivative. Valid for any fixed M and slow support (no linear high forcing).

## 3. Gaussian local leading and derivative by exact trace, not Wick approximation of true model

Set f(r)=a+(ũ/2)x(r)^2≥c0, A_x=P_H M_f P_H+(A−aI). Exact Gaussian mean W_i^γ=(1/(2V))Tr(M_i A_x^-1).
Let Q_H complement H. Direct inverse identity
 A_x^-1−P_H M_{1/f}P_H = A_x^-1 [P_H M_f Q_H M_{1/f}P_H − (A−aI)P_H M_{1/f}P_H].
First term rank ≤b (boundary shifted by support f≤2L), b=O(R² L) for fixed/mesoscopic L; norm bounded C_M. Second full trace norm≤C_M N_H δ_K. For derivative in fixed direction e_j, ∂f=ũ x e_j has support≤2L and bounded. Differentiate displayed identity; ∂A_x^-1 and ∂(1/f) bounded in op uniformly, and derivative of rank-factor P_H f Q is still supported boundary, hence same trace norm bound for derivative. Trace M_i product P_H e_i P_H ×P_H 1/f P_H differs from trace P_H e_i/f P_H by fixed i boundary rank O_i(R²), differentiated similarly. Thus
 W_i^γ(x)= (n/2)∫ e_i/f+O_M(n δ_K+L/R),
 **∂_j W_i^γ=−(n ũ/2)∫ e_i e_j x/f²+O_M(n δ_K+L/R).**
Main derivative symmetric i,j for arbitrary bounded x; actually W≈ gradient of local scalar ∫F(x), F′(z)=n/[2(a+ũ z²/2)]. This is true one-component local geometry. Smooth field f may not have finite support for 1/f, but rank bound only relies on finite support f and ∂f, not inverse. No illicit smooth sharp-cutoff replacement.

Combining §2 and §3, genuine conditional thermal mean curl:
 **|∂_i W_j^ν−∂_j W_i^ν|≤C_M[n^{3/2}√log R+n δ_K+L/R].**
For fixed L, outer shell n≈R^-2/3 (radial thickness R^{1/3}, so boundary count lower remains valid), δ_K≈n: absolute error O(R^-1√log R), relative to natural order-n derivative scale O(R^-1/3√log R). This generalizes the earlier at-origin curl-slope R^-1/2 with a weaker rate but for nonzero bounded slow low fields; at x=0 the derivative leading is zero by parity, no nonzero comparison claimed there. 
This is a signed leading cancellation of true nonGaussian conditional instantaneous cross Hodge Schur for a real bounded class of low backgrounds. It does not cover true full low background with high harmonics (x³ may directly excite H; no P_H x³=0), true active conditioned law, Q compressed full dynamic feedback or actual physical Jp normalization. Repeated shell RG must separately prove effective operator closure. No physical integration, Gate D not passed.
