# 真相互作用被动高条件压缩：明确生成局域项、实际 shell 匹配与不可删除余项

数学-only；real Fourier sharp Galerkin，真实 quartic Gibbs μ，固定 low/high split，非高斯、无新增物理采样。先处理 exact Schur mixed block，再处理 constant-low-background 的真正 frozen-high instantaneous first-order physical J drift（两者不是同一对象）。原 r 可负，只要 high conditional η=min_H(K+r)>0；shell αR≤|p|≤R, fixed α>0，u bounded nonnegative, |r|=O(R)，则 η~R²。该 scale 条件与原独立校准参数相容性须另外核实，不直接声称临界族。

## 1. 真 conditional mixed BT Schur：一个实际低条件向量和剩余张量

P_c=Eμ[·|x_low], Q_c=1−P_c, A_H=−L_H on Q_c，conditional high BL gap。C_{T,a}=½Σ_{p+q=a, at least one high}X_pX_q，C̄_a=C_a−P_c C_a，U=Q_c D_T P_c=C̄·∇low。L_H P_c=0；previous T0=−g[L_H,X] with X=U+U*, hence T0 P_c=g A_H U, P_c T0=−g U* A_H. B=−½ div_μ V, V=physical J vertex. Exact instantaneous high Schur mixed block

    P_c (B Q_c A_H^-1 Q_c T0 + T0 Q_c A_H^-1 Q_c B) P_c
      = g P_c (B U−U* B) P_c.

Define π(x)=low Gibbs marginal, k_a(x)=Eμ[B C̄_a|x]. Then <f,(BU−U*B)g> = Eπ[k·(f∇g−g∇f)], i.e. operator 2 k·∇+div_π k. In earlier notation <g,[B,X]f> uses g,f swapped; consistent. This is skew **current kernel**, not a quadratic gradient drift itself (under physical Φ→−Φ, B and C̄∇f odd as appropriate, k transforms odd). It is only the T0 contribution to true BT; T_r and full memory still present.

Let M_{aℓ}(x)=E[C̄_a V_l^ℓ|x]. Conditional low weighted-divergence identity (differentiate μ_x under integral):

    E[C̄_a div_{μ,l}V_l|x]=div_π M_{a·}−E[V_l·∂_l C̄_a|x].

Therefore exact full k_a=.5 E[V_H·∂_H C_a + V_l·∂_l C̄_a|x]−.5 div_π M_{a·}. This retains the true conditional tensor, including derivative of conditional mean and interaction. It provides a concrete low operator to test but not local scalar C2 reduction. High gap by itself does not control this low derivative/covariance tensor or all propagating BT arms. The prior conditional K′(0) area counterexample rules out a universal static deletion; complete finite-h Gaussian cancellation used other dynamic graphs.

## 2. Exact frozen-high effective first-order J source (instantaneous adiabatic piece)

Fix low x. Conditional μ_x(dy)∝exp(−U(x,y)), high generator L_H^x. Let χ_H solve L_H χ_H=div_{μ_x,H}V_H, E_x χ_H=0. This is actual conditional stationary J tangent (positive high gap). If high fast law is replaced by its own stationary conditional law at each low x, the instantaneous effective low drift J derivative is

    V_inst,l(x)=E_x[V_l]−Cov_x(G_l,χ_H)=E_x[V_l−∇_l χ_H].

Last equality from differentiating E_x χ_H=0 and ∂_l log μ_x=−(G_l−E_xG_l). It is an exact conditional equilibrium derivative, not assertion that true low process is Markov or that memory is negligible. To identify whether actual high source generates C2, examine constant background x=m e0, all other low coordinates zero. With y high (mean-zero spatial), set

    Z=∫y², ZK=<y,Ky>, Q3=∫y³, Q4=∫y⁴, A(m)=E_m ZK.

G_0=r m+(u/6)m³+(u/2)m Z+(u/6)Q3. V_J,0=−2 ZK, V_J,H=−2mKy+V_N, V_N=−2P_H(yKy). The first high part is gradient of −m ZK, so χ_H=−m(ZK−A(m))+χ_N, χ_N actual high Poisson score L_H^m χ_N=div_{μ_m,H}V_N, centered. Exactly

    V_inst,0(m)=−2 A(m)−m A′(m)−R_N(m),
    R_N(m)=Cov_m(χ_N,G_0)
          =(u m/2) Cov_m(χ_N,Z)+(u/6) Cov_m(χ_N,Q3).

Parity y↦−y,m↦−m makes A and R_N even. At m=0, ∂_m U=u Q3/6, ∂_m² U=u Z/2 (m-dependent constants don't affect conditional expectation). Thus

    A″(0)=−(u/2) Cov(ZK,Z)+(u²/36) Cov(ZK,Q3²).

The exact quadratic coefficient of V_inst,0 is

    [m²]V_inst,0=u Cov(ZK,Z)−(u²/18)Cov(ZK,Q3²)−½R_N″(0).

This separates an explicit mean+gradient **physical J–u generated local background response** from the true non-gradient high residual score. In Gaussian perturbation u→0, coefficient of the first two terms at order u is 2uΣ K/q², matches the two J–u one-loop orientations; at finite u the following stronger actual conditional estimate holds.

## 3. Actual high-shell moment lemma from true Schwinger–Dyson

At m=0, conditional μ0(y)∝exp[−.5<y,(K+r)y>−u Q4/24], even, η≥cR². Strong convexity gives Gaussian concentration of every linear y(z) with variance proxy Σ_H e_k(z)²/η=n_H/η=O(R) (complete symmetric Fourier basis and zero mean). Hence E∫y^{2k}=O(R^k) for each fixed k. BL/Poincare:

    Var Z ≤4 EZ/η=O(R^-1),
    Var Q4 ≤16 E∫y⁶/η=O(R),
    E Q3²=Var Q3 ≤9 E∫y⁴/η=O(1).

Also E||∇Q3||⁴≤81 E[(∫y⁴)²]≤81 E∫y⁸=O(R⁴). Let M=(E Q3⁴)^1/2. Poincare applied to Q3² gives M²≤(E Q3²)²+(4/η) M (E||∇Q3||⁴)^1/2 ≤C+C M, hence M=O(1), Var Q3²=O(1). All moments are actual conditional quantities, no Wick substitution used.

Radial integration by parts on high y gives, for any smooth polynomial F,

    Cov(ZK,F)=E[y·∇F]−r Cov(Z,F)−(u/6)Cov(Q4,F).

This follows from E[(ZK+rZ+uQ4/6−n_H)F]=E[y·∇F]. Thus

    Cov(ZK,Z)=2 EZ+O(|r|/R+u)=2 EZ+O(1),
    Cov(ZK,Q3²)=6 E Q3²+O(|r|/√R+u√R)=O(√R).

Further weighted radial SD with K_H^-1 y gives exact

    EZ=Σ_H K_k^-1−r E<y,K_H^-1 y>−(u/6)E<K_H^-1 y,P_H y³>.

Bound second term |r| K_min^-1 EZ=O(1); third ≤(u/6)K_min^-1 sqrt(EZ E∫y⁶)=O(1). Hence actual conditional

    EZ=Σ_H K_k^-1+O(1),
    u Cov(ZK,Z)−u² Cov(ZK,Q3²)/18=2u Σ_H K_k^-1+O(√R).

Actual nonGaussian high conditional law therefore gives the SAME leading extracted scalar m² coefficient as the Gaussian J–u bubble, with an o(R) rigorously paid error, at bounded u, |r|=O(R). For shell αR≤|k|≤R, Σ_H1/K=(4π/9)(1−α)R+o(R). This is a genuine interacting static conditional result, not extrapolation of one-loop. It does not prove that nonconstant low backgrounds generate exactly same C2 spatial tensor.

## 4. Precise remaining source; not paid by high gap alone

R_N″(0) is independent actual high conditional Poisson derivative. Exact dual form: let −L_H^m ψ_m=G_0−E_mG_0, then R_N(m)=E_m[V_N·∇ψ_m], since div_μ V_N=L_Hχ_N. Need a true signed bound on its second m derivative (and analogous nonconstant low mode response) to show total generated local C2 coefficient. Simple gap bound ||χ_N||≤η^-1/2||V_N|| is too crude: pointwise concentration of y and Ky allows ||V_N||=O(R³), hence score O(R²), while Q3 L² only O(1); derivatives of conditional Poisson and cubic/quartic weights are not thereby o(R). Likewise the mixed BT tensor from §1 is not identical to this adiabatic V_inst, and real memory/camera fixed-h requires additional estimates. These are concrete measurable/analytic missing operators, not a claim no cancellation can occur.

Thus strict result identifies a leading C2-like constant-background piece within actual nonGaussian conditional instantaneous physical J response, with residual explicit. It does not by itself pay all BT mixed compression, normalized p_R, actual fixed-drive or Gate D. No physical simulation or confirmation used.
