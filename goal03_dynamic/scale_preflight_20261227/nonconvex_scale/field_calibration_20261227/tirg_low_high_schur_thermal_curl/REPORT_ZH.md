# 低—高 leading Hodge cross 与真实 conditional thermal curl：被动 clamped instant Schur 的精确对接

原 fixed h=.004, physical nonGaussian passive reference (weak source corner). 上一份 low/high primitive leading B_{LH}^0=g_R P_L M_X P_H, error O(R^-1+7α/4). 先前实际 thin-shell static theorem 在 clamped low center 发现低局域梯度项 Θ(n) 和较小 residual O(n²+R^-1 n)。下面给出这二者何时真正是同一个有号 instantaneous Schur 方向，明确 full propagation 未证。

## 1. 真实际 conditional high generator 的精确 quadratic source identity

以 engineering X, D=1. 对 fixed nonzero low a，令 E_a^HH=.5 Σ_{j+k=a,j,k∈H} X_j X_k（复 Fourier 记号取实方向；zero mode noise trace 另付）。实际物理 low active HH drift b1_a^HH =g_R/2 Σ(K_j+K_k−K_a) X_j X_k。写真实 reversible mixture generator L_s,H conditional at low x:
 L_s,H X_j=−(K_j+r)X_j−(u/6) C_j+G_j, C_j=(P X³)_j, G=∇_X log(ρ_s/μ_pass).
Apply product rule, trace zero because a≠0:
 **b1_a^HH=−g_R L_s,H E_a^HH−g_R(K_a+2r) E_a^HH−(g_R u/6) Σ_HH C_j X_k+g_R Σ_HH G_j X_k.**
Actual conditional stationary L_s,H⇒ E_{ρ_s,H|L} L_s,H E_a=0. Thus large bare kinetic low force derivative converts exactly to high conditional boundary/phase, not universally small; thermal/G terms remain. On actual conditional test r,
 〈r,−L_s,H E_a〉=E ∇_H r·∇_H E_a (actual µ conditional).
For a high partner k=a−j retained, ∇_H E_a=M_X row a (projected HH; missing low–high products must be accounted separately). Hence **this exact kinetic derivative is precisely the leading conditional-gradient contribution of B_LH^0 when both field legs high**. No Gaussian dynamics replacement. Center C_j=3 E Z X_j+(C_j−3EZ X_j) (baseline chosen from same actual law) changes scalar coefficient to K_a+2r+u EZ=K_a+2r_eff; remainder centered quartic still actual, cannot replace by Hartree masses. Active true G term not dropped.

## 2. Passive conditional instantaneous anti-curl identity

At weak passive base, conditional ν_x=μ_pass(H|L), reversible S_H=−L_H^ν (engineering, on high-centered tests), true strongly convex safe high. Low instantaneous Q source for a low function q_g:
 B q_g=Q L_pass q_g=−Σ_j ∂_j q_g (F_j−Eν F_j),
 F_j=∂_{x_j} U_eng (potential derivative in engineering X).
In the clamped leading instantaneous high corrector **w_g^cl=S_H^-1 B q_g**. This is a mathematical step, not claiming full Q propagator/clamped equality.
For a low function q_f, cross B_LH^0 primitive with ∇_H w_g^cl:
 ᴹ(f,g)=g_R E_low Eν Σ_i (∂_i q_f) ∇_H E_i·∇_H w_g^cl
          =−g_R E_low Σ_{ij}(∂_i q_f)(∂_j q_g) Covν(E_i,F_j).
Signs follow S_H w_g=B q_g and conditional Dirichlet. E_i=(P X²)_i/2 or its HH part matching chosen block, with actual same block. Thus
 **ᴹ(f,g)−ᴹ(g,f)=−g_R E_low ∇q_f^T [C−C^T]∇q_g,  C_ij=Covν(E_i,F_j).**
Conditional differentiation exact:
 ∂_j Eν E_i = Eν ∂_j E_i−Covν(E_i,F_j)
 because potential U_eng includes inverse temperature already. For E_i=∂_i cubic scalar C, partial derivative symmetric; for E_i^HH independent of low, both partials zero. Hence
 **C_ij−C_ji = ∂_i Eν E_j−∂_j Eν E_i.**
The entire leading instantaneous antisymmetric cross depends precisely on **thermal mean conditional curl**. If the leading conditional E vector is genuine local gradient (not merely each term positive), its contribution to this anti-curl vanishes exactly. This identifies which static quantity may cancel, rather than equating a scalar local mass to global Jp.

## 3. Link to true thin-shell theorem and limits

At low x=0, nonzero charged E_i^HH mean zero by translation; ∂_j conditional mean zero by high inversion (F_j cubic high odd). First nontrivial low expansion Hess:
 ∂_j∂_k Eν E_i = −Covν(E_i,∂_{jk}U_eng)+cumν(E_i,F_j,F_k)
for E_i^HH independent x, with mean terms automatically centered. In normalized physical ψ, same formula with V and V²; ∂_{jk}U_phys contains local quadratic operator. Prior true safe thin shell result evaluates this kind of quadratic and cubic conditional response with fixed external charges, leading local field-gradient and n²/boundary remainder. **One must match normalization and exact E_i support**; theorem about generated force coefficient ≠ automatically this curl. If verified that leading conditional E_i Hess is fully symmetric i,j,k, its order-n anti-curl cancels; residual symmetry defect is O(n² or boundary) at that derivative. This is a concrete signed target for shell locality proof.

Full actual mixed movie not paid: Q compression includes low derivatives (S=−QLQ rather than S_H), full Psi_t bounded reached high corrector is not just S_H^-1 B q; time retardation and low projector derivatives remain. Actual ρ_s high conditional has G, its conditional score derivative differs from ν, and low/high E support for propagated fields v crosses more than I. Neither this exact instantaneous curl identity nor local passive gradient dominance excludes pure J² at actual .004. The next step is to control actual S vs S_H signed response on this specific thermal curl, plus actual transported conditional G defect. No new integration, gate remains open.
