# 真被动 Gibbs 高混合核：charged spectator derivative 的正幂抑制（其余未付）

Pure mathematics, no new trajectories, unchanged b,c observables and h=.004. Actual interacting passive Gibbs at r>0,u=1 fixed, Fourier ball cutoff R, K=9|k|², full real Fourier coordinates. Distinct from actual active .02 and nonconvex critical family. This is an actual interacting source subterm, not total fixed h or Gate D.

## 1. Conditional Schwinger–Dyson at actual u (not Gaussian selection)

Let κ_p=K_p+r, C_p=(φ³)_p, W=∫φ⁴/24. Choose T={p:|p|≥ηR} with fixed η∈(0,1), retained cutoff and symmetric T; low L complement contains ±i,±j and ±i±j for fixed distinct i,j up to conjugacy, large R. Condition on X_L. For high p and any smooth polynomial F, exact high IBP (formal complex derivative is real Fourier convention):

    κ_p E_H[X_p F] = E_H[∂_{−p}F] − (u/6) E_H[C_p F].

For p,q both high and arbitrary F:

    (κ_p+κ_q) Cov_H(X_pX_q,F)
       = E_H[X_q∂_{−p}F+X_p∂_{−q}F]
          − (u/6) Cov_H(C_pX_q+C_qX_p,F).

The constant Gaussian delta contraction cancels in covariance; these are true conditional Gibbs identities for every fixed low configuration, not conditional translation invariance. Analogous single-high product with low X_q: κ_p Cov_H(X_pX_q,F)=X_q E_H[∂_{−p}F]−(u/6)Cov_H(C_pX_q,F).

As in fn_history_high_ward, U_i=(1/2) Σ_{a=±i}X_{−a} Σ_{k+l=a, at least one high} X_kX_l, normalization to raw power. U_i lacks ±j; in real low j coordinate, ∂_{j} Ubar_i = Cov_H(U_i,∂_j U_pot)= (u/6)Cov_H(U_i,(φ³)_j in real coordinates). Thus conditional projection X in [B,X] has exact interaction derivative, not commuting with ∂. K=μ[f_j Cov_H(B,U_i)−f_i Cov_H(B,U_j)] where B=−.5 div_μ V. Conditional partial divergence split gives
    Cov_H(B,U_i)=.5 E_H[V_H·∇_H U_i]+.5 E_H[V_L·∇_L Ubar_i]−.5 div_{μ_L} E_H[V_L Ubar_i].
Integrating against f_j yields spectator low ∇f_j·Cov_H(V_L,U_i) and the two others. This is a tractable genuine component of the full mixed source.

## 2. Kinetic source in true V_{J,j}^{HH} loses its leading K

For charged spectator output j, V_{J,j}^{HH}=−Σ_{p+q=j,p,q∈T}(K_p+K_q) X_p X_q (the symmetrized 2φΔφ vertex, no extra factor). Define Pair_j=Σ_{p+q=j,p,q∈T}XpXq. The previous exact SD gives

    Cov_H(V_{J,j}^{HH},U_i)
      = −Σ E_H[X_q∂_{−p}U_i+X_p∂_{−q}U_i]
        +2r Cov_H(Pair_j,U_i)
        +(u/6) Cov_H(Σ(C_pX_q+C_qX_p),U_i).

The last quartic-cubic covariance remains a real term, not zero. The first derivative, however, is now a sum of X_{−a} E_H[X_q X_{a+p}] (and swapped, constant multiplicities) where a=±i. Its pair charge q+a+p=j+a≠0. q is high by construction, a+p retained otherwise term absent. No assumption of conditional translation symmetry is needed: it is the exact nonzero charge that kills δ_{q,−l} in SD.

For q,l=a+p both high, perform two SD steps on actual Gibbs:

    E_H[X_qX_l]
      = −u/(6κ_q) E_H[C_q X_l]
      = −u/(2κ_qκ_l) E_H[(φ²)_{q+l}]
          +u²/(36κ_qκ_l) E_H[C_q C_l].               (1)

∂_{−l} C_q=3(φ²)_{q+l}, exact spherical cutoff (polynomial projection does not truncate intermediate products). If l lies low, it is a boundary term: E_H[X_qX_l]=−u X_l E_H C_q/(6κ_q). Because p is high, l=a+p differs by fixed a and crosses the threshold only in shell width |a|. Thus high interaction cannot regenerate the Gaussian disconnected term even at u=1.

## 3. Actual positive-r fixed-u power bounds for this term

All statements here under actual positive r fixed (r=1 included), u fixed≥0, dimension3. Constants may depend on r,u,i,j,η, not R. H actual conditional high BL and full true Gibbs strong convexity Hess U≥diag κ. Brascamp–Lieb mgf bound follows under any linear tilt, same Hess lower, hence centered scalar Fourier coordinate subGaussian variance proxy 1/κ, and centered local φ(x) subGaussian proxy Σ_p κ_p^-1=O(R). Actual full mean zero by global sign symmetry. In particular E||C||²≤E∫φ⁶=O(R³), E||C||⁴≤E(∫φ⁶)²≤E∫φ¹²=O(R⁶) (unit torus and projection contraction). Low external polynomial factors F_L of fixed degrees in fixed low modes have every fixed Lp uniform, including f_j actual centering and X_{−a}.

For fixed nonzero k=j±i, translation invariance gives μ Q_k=0, Q_k=(φ²)_k. Genuine matrix BL bound:
    E|Q_k|² ≤4 Σ_p κ_p^-1 E|X_{k−p}|² ≤4 Σ_p (κ_p κ_{k−p})^-1 = O(1).
The last sum converges in 3D by |p|^-4. Complex normalization via two real components gives same estimate (or conservatively a fixed ×2 factor). This is not Wick approximation. It also controls conditional mean Q_k by Jensen.

For two-high term (1), denominators κ_qκ_l≥cR⁴, number of pairs O(R³). After an arbitrary such F_L multiplication and actual expectation, charge first term is bounded by O(u/R)||F_L||₂ ||Q_k||₂ =O(u/R). The second term sum |C_q C_l|≤||C||², so O(u² R^-4)||F_L||₂ ||||C||²||₂=O(u²/R). For one-high boundary, Σ_{l in boundary}|X_l|²=Z_bd, shell has O(R²) indices, each high-ish variance O(R^-2), and E Z_bd²=O(1) by subGaussian fourth moments and Cauchy. Therefore
    E |F_L| Σ |X_l C_q| /κ_q
     ≤ const R^-2 ||F_L||₄ ||Z_bd||₂^1/2 ||C||₂=O(R^-1/2).
The inverse shell denominators are true κ, all actual high conditional means are bounded by conditional Jensen/tower, not by Gaussian law. The full kinetic derivative source in the above Cov_H(V_{J,j}^{HH},U_i) has genuine absolute price O(u R^-1 +u² R^-1+u R^-1/2) counting both pair legs. If a buffer/only inner HH ensures l also high, the boundary term is absent and O(R^-1) holds. At bare r=u=1 this is a positive-power bound on **this derivative component only** including fixed low spectator weights. No assumption on conditional low independent fields.

## 4. Why this is not the total Jp bound

The other source term (u/6) Cov_H(Σ C_p X_q+...,U_i) remains. Conditional BL gives inverse η_R~R² but its gradient may contain high sums and quartic φ², so it can carry actual O(1) or larger weighted size; no signed estimate equating it to derivative term. Similarly the high V component .5 E V_H·∇_H Ubar, low other vertices, exact score endpoint terms, and true semigroup derivative/leakage are not controlled by (1). Nonconvex r_R<0 and potentially scaling u_R require fresh moment control. Even where conditional high η_R remains positive, the full-field strong convex BL and fixed low moments used in section3 do not transfer; the independent physical p_R lower bound needed for relative Jp is not supplied. The source selection rule is therefore no longer just Gaussian, but only a specific connected kinetic term is suppressed. Gate D unchanged.
