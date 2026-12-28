# Actual half-density primitive current 的有限 h endpoint 消元

补充 ACTUAL_FAR_CROSS_PHYSICAL_SCORE_ZH.md 与 root tirg_low_high_leading_current/REPORT_ZH.md。原实际 μ=ρ_s, engineering D=1, L=L_s, d parity, H=−L. True original h=.004，no acquisitions. B 任意兼容 smooth antisymmetric Fourier primitive/sub-block，δμ B_i=Σ_j(∂_j B_ij+B_ij∂_j logμ)，divμ δμ B=0。此处 B 是物理 drift Hodge primitive，不是 half-density scalar B_density=−(Ld)/2；后者另记 C_dens。

## 1. Actual direct J primitive is an exact commutator

Write true quadratic b1=δμ B+∇χ+Rγ, Rγ=−B∇log(ρ_s/γ) if full reference primitive, or include omitted blocks in remainder. Define U=Π_sol^{μ}(Rγ−dG), so V_a=δμ B+U. V_s=Π_sol(d b1). Product identity δμ(dB)=d δμ B+B∇d, so
 V_s=δμ(dB)−Π_sol(B∇d)+Π_sol(d∇χ+d Rγ).
Subtract d V_a and use d∇χ=∇(dχ)−χ∇d:
 **V_s−dV_a=Π_grad(B∇d)−Π_sol(χ∇d)+Π_sol(dRγ)−dU.**
This exact split holds for arbitrary B chosen and retains all physical residual; no claim each term small.

Actual half-density mixed λθ generator J=(V_s−d V_a)·∇−(V_a·∇d)/2. Primitive piece
 J_B=Π_grad(B∇d)·∇−(T_B d)/2, T_B=δμ B·∇.
Let ∇ζ=Π_grad(B∇d), unique up to constant in actual homogeneous form closure. divμ(B∇d)=−T_B d since antisymmetric Hessian contraction vanishes. Therefore Lζ=−T_Bd, and
 **J_B=(1/2)[L,M_ζ].**
Finite R existing true stationary gap/domain legitimizes ζ solution (no uniform gap required); B polynomial, previous true G/d tail ensures gradient source integrable. On compatible form tests, all identities extend by cutoff. Exact time insertion becomes endpoint
 ∫₀^h P_{h-t} J_B P_t dt = (P_h M_ζ−M_ζ P_h)/2.
No primitive bulk current term remains in direct J. In particular true far HL thermal block obeys same identity. However C_dens/T_B double Duhamel and other direct J residual pieces survive, so this is not full mixed current cancellation.

## 2. Endpoint test has actual homogeneous energy dual without gap

For real bounded f,g, k=(P_h f)g−f P_h g has μ mean zero. Write F_t=P_{h-t}f,G_t=P_t g. Exact k=∫[(L F_t)G_t−F_t L G_t]dt. Weighted integration by parts:
 <ξ,k>=−∫E ∇ξ·(G_t∇F_t−F_t∇G_t)dt.
Thus ||H^-1/2 k||≤√(h/2)(||g||∞||f||₂+||f||∞||g||₂), true actual stationary energy, no uniform spectral gap. H^-1 k can be interpreted via weak homogeneous solution η with ∇η uniquely defined. Since Hζ=T_B d,
 <ζ,k>=<∇ζ,∇η>=<B∇d,∇η>=−<d,T_B η>.
The actual primitive direct J contribution is half this quantity. Last equality antisymmetric IBP, Hess η cancels; exact core/extension can equivalently define scalar pairing weakly if product terms need domain. This replaces ∇d by actual scalar parity projection on physical weak-current resolvent, and avoids estimating ζ L². The necessary normalized directional current/sign overlap still unproved. For fixed sub-block near/small transfer, may instead price weighted B∇d when physical ∇d norm appropriate.

## 3. Relation to true thermal high identity and actual R* bubble

Root identity for fixed low nonzero a and both high partners E_a^HH=(1/2)Σ_{j,k∈H:j+k=a}X_jX_k, original active HH low quadratic source β_a^HH:
 β_a^HH=−g L_{s,H} E_a^HH−g(K_a+2r) E_a^HH−g u/6 Σ C_j X_k+g G_H·∇E_a^HH.
Correct: gradient source coefficient |∇φ|² Fourier −9 j·k=(K_j+K_k−K_a)/2, and L_{s,H} E=−Σ (K_j+r) X_j X_k−(u/6)Σ C_j X_k+G_H·∇E plus zero diffusion trace a≠0. Thus exact given engineering D=1, H symmetric and complete paired j,k, no conditional heat replacement. Conditional mean of L_{s,H}E zero at each low x under true μ conditional. With low-only test w_a(x), multiply d:
 <d w_a,−L_{s,H}E_a>=E w_a∇_H d·∇_H E_a.
This is exactly low row primitive source B∇d for leading HL multiplication B_{a,H}=+g ∇_H E_a (with E over all terms having high component; HH restricts terms appropriately). For full reached W or W_s, w_a not low-only and derivative E d ∇_H w_a·∇_H E_a remains. Root's kinetic, quartic, G terms retained. Low-only conditional mean derivative zero only before multiplying d or reached test; actual half-density J organizes corresponding B∇d into gradient projection and endpoint as §1, not pointwise vanishing.

R_f*=Q[2∇d·∇f−L P_L(df)] after previous central high cancellation. In double bubble r=S_Q(a)Q T_B P_b g, r high-centered. One can write <r,−L P_L(df_L)>=<df_L,[L,P_L]r>=<df_L,(∂_a−L)r>. Integrating by parts in a cancels R* explicit gradient and returns original C_dens multiplication, so this is not a second independent reduction. J_B endpoint and R* double term are different pieces; no identity says they cancel after arbitrary P/Q compression. True f_L,g_b reached generally have high dependence and mixed gradients. The finite h cancellation we do prove is direct J primitive bulk→endpoint, and independent prior central high R* cancellation; remaining actual propagated mixed kernel needed.

## 4. Equivalent actual reversible density-tilt coexact derivative

For real auxiliary ρ_λ=(1+λd)μ, the primitive solenoidal flux of δ_{ρ_λ}B is ρ_λ δ_{ρ_λ}B=μ[δμ B+λ δμ(dB)]. Actual primitive flux has derivative V_s^B=Π_sol(d δμ B)=δμ(dB)−Π_sol(B∇d). Thus primitive family differs by −λ μ Π_sol(B∇d). With coexact orientation <δμ B,F∇G>=E∇F^T B∇G, true derivative of primitive skew pair in ρ_λ is E d∇F^T B∇G + E∇D F^T B∇G + E∇F^T B∇D G. Subtract correction <Π_sol(B∇d),F∇G>; let W_s=Π_sol(F∇G). Weighted IBP gives correction −<d,δμ B·W_s−∇F^T B∇G>. Therefore direct density d times B-gradient product cancels exactly between true current adjustment and coexact measure derivative, leaving <d,δμ B·W_s> and propagated two B forms. This is consistent with original direct mixed formula (not independent smallness). It also clarifies why using only norm of primitive d term overcounts or misses exact signed cancellation. All tests and physical p normalization remain actual; no Gaussian replacement.

No new physical integrations; Gate D remains NOT PASS.
