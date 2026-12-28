# Actual physical safe high shell: residual conditional score curvature without differentiating score

Mathematics only, true nonGaussian passive conditional μ_X; scaled low background X=x/√R, high ψ=y/√R, V=R³, Y=X+ψ, K'=K/R², r̃=r/R²,ũ=u/R, safe H0=K'+r̃≥c>0. Fixed finite low charge family outside H (all bounded sums excluded). Use root general Schatten-p closure under k_p=ũ(2p−1)(N/V)/(2c²)<1 with p≥6 (strict margin). No physical sampling or full high/active transfer. Main strict result: normalized conditional residual curvature uniformly O(1) on this safe shell, not its sign or leading local coefficient.

## 1. Exact physical scaling and score-free formula

Conditional potential U_X=V[<Y,(K'+r̃)Y>/2+ũ∫Y⁴/24]. B_a=∂_{X_a}(U_X/V) is normalized low force, G_a^{physical}=R^{5/2}B_a. Define T0(ψ)=−2P_H(ψ K'ψ), V_r(X,ψ)=T0−[P_H M_XP_H,K']ψ, the residual high nongradient after removing Q_X gradient. Here V_rem^{physical}=R³ V_r. For actual residual score L_y χ_rem=div_{μ_y} V_rem, weighted divergence identity gives

    Cov(G_a,χ_rem)=E[V_rem·∇_y(−L_y)^−1(G_a−EG_a)].

L_y=R^-1 L_ψ, ∇_y=R^-1/2∇_ψ, hence exact normalized

    ℛ_a(X)=Cov(G_a,χ_rem)/R³=E_X[V_r·w_a],
    w_a=D^-1∇B_a=∇Φ_a, −L_ψ Φ_a=V(B_a−EB_a), D=(−L+Hess U)/V.

Sign positive. Physical m² curvature normalized by R² equals corresponding second X derivative of ℛ_a. This replaces unknown high score by actual Poisson vector, no approximation.

Let g_a=∇B_a, H_a=Hess B_a, W_a=∇w_a symmetric; t=D^-1 V_r, T=∇t (not symmetric). At X=0, w_a source cubic B_a=ũ C_a/6 up to deterministic; t source quadratic translation-equivariant, mean0 (no zero high mode). Its derivative DV_r (at X0 −2P[M_{K'ψ}+M_ψ K']P) has normalized Schatten p bounded, so general nonsymmetric root bootstrap applies to T,t. w_a,W_a similarly. Spatial Lp and normalized Schatten p uniform. K' on high fields can be extended by a smooth compact supported Fourier multiplier identically K' on shell, hence uniform Lp bound on growing periodic torus (periodized kernel L1 bound); no sharp ball Lp boundedness assumed.

## 2. Exact material derivative and first derivative identity

For any actual scalar/vector A(X,ψ), derivative of conditional expectation is E_X[𝒟_q A], where

    𝒟_q=∂_{X_q}−w_q·∇_ψ,

by true covariance HS; note minus sign. D'_q= g_q·∇+H_q. The direct derivative of w_a has source ∇B_aq−W_a g_q−H_q w_a. To avoid uncontrolled W_a g_q, pair with t and combine with measure derivative. Tensor Witten identity D2 W_a=H_a−ũ P M_{Y w_a}P, D2=-L/V+H·+·H, H=Hess U/V. Apply D2 to w_p⊗t product and integrate. Exact

    ∂_p ℛ_a = E[V'_p·w_a − (DV_r w_p)·w_a + t·g_ap
                    −H_p(t,w_a)−H_a(t,w_p)+ũ∫Y t w_a w_p]
                 −(2/V) E Tr(W_a W_p T^T).

g_ap=∇B_ap, V'_p=−[P_H M_{e_p}P_H,K']ψ; H_p(...) real bilinear. Tensor contraction term comes from product rule −L(t⊗w_p)/V; transpose orientation matters (T nonsym). At X=0 parity makes first derivative zero (ℛ even under simultaneous X,ψ inversion). All listed terms finite and bounded actual normalized. This is differentiable finite R true conditional response, not replacing active law.

## 3. New exact equations paying second material response in D-energy

Define ξ_aq=𝒟_q w_a=∂_q w_a−W_a w_q, τ_q=𝒟_q t=∂_q t−T w_q. Key cancellation of the dangerous direct W_a g_q term:

    D ξ_aq = g_aq−H_q w_a−H_a w_q+ũ P(Y w_a w_q)
                +(2/V) div_μ(W_a W_q),
    D τ_q = V'_q−H_q t−DV_r w_q+ũ P(Y t w_q)
                +(2/V) div_μ(T W_q).

Divergence acts on final coefficient index of matrix. Derive using D(W_a w_q)= (D2 W_a) w_q +W_a D w_q−2W_a H w_q−(2/V)Σ_i(∂_i W_a)(∂_i w_q); since D w_q=g_q, the two W_a g_q terms plus H combine to (2/V)[W_a Lw_q+Σ∂W_a∂w_q]= (2/V)div_μ(W_a W_q). Same nonsymmetric T formula. This holds at any low X where regularity justified, then evaluate X0. No score derivative needed. For finite R parameter derivatives of high conditional law/Poisson, strict high Hessian and polynomial coefficient changes give differentiability via localized elliptic inverse; small X preserves convex high Hessian (quartic Hess nonnegative), tails integrable. Equations can be read weakly; divergence acts in form dual.

At X0, local sources on RHS each L² uniformly bounded by actual p≥6 spatial moments of w,t,ψ and smooth K' multiplier. For divergence, test arbitrary z:

    |(2/V) E z·div_μ(W_a W_q)|
      ≤2 ||z||_D [E||W_a W_q||_HS²/V]^1/2=O(||z||_D),

normalized Schatten4 Hölder; same T W_q. Hence ||ξ_aq||_D,||τ_q||_D≤C; in particular vector L², weighted ψ² norm, and normalized derivative HS² E||∇ξ||²/V, E||∇τ||²/V all bounded. This stronger result needs only first tensor Schatten closure, not second derivative score bounds.

## 4. Explicit second curvature ledger and boundedness

Apply material derivative 𝒟_q to integrand of first derivative (§2) and take E at X0, including trace. This is exact ∂pq ℛ_a. Every derivative can use the following explicit substitutions:

    𝒟_q w_a=ξ_aq, 𝒟_q w_p=ξ_pq, 𝒟_q t=τ_q,
    𝒟_q W_a=∇ξ_aq+W_a W_q, 𝒟_q T=∇τ_q+T W_q,
    𝒟_q Y=e_q−w_q,
    𝒟_q V'_p=−DV'_p w_q,
    𝒟_q DV_r=DV'_q−D²V_r[·,w_q],
    𝒟_q g_ap=ũ P(e_a e_p(e_q−w_q)),
    𝒟_q H_p=ũ P M_{e_p(e_q−w_q)}P (and analogous H_a).

All signs follow derivative of Y=X+ψ along ∂−w_q∇. This is a complete algorithmic second derivative ledger (seven first integrands, ordinary product rule on each), using only actual μ at X0. For example ψ-like Y t w_a w_p derivative includes (e_q−w_q)t w_a w_p +Y τ_q w_a w_p+Y t ξ_aq w_p+Y t w_a ξ_pq. Each term uniformly bounded: first fields spatial p≥6, any occurrence ξ/τ in L² multiplied by ≤three known fields in L^6; DV terms move K' by adjoint onto known fields and use uniform smooth multiplier bound. Trace derivative inserts ∇ξ or ∇τ (normalized S2) into product of two W/T (normalized S4), or inserts W W_q giving product four matrices S4. All normalized trace expectations bounded. Therefore

    |∂_{X_p X_q} ℛ_a(0)|≤C (safe physical high shell),

with C uniform in R under stated margin. This pays the scalar residual score-curvature size at physical normalized scale, **not o(1)**, not sign, not equality to C2 coefficient. Residual may compete with the extracted mean+gradient terms.

## 5. First-layer locality of residual t and precise remaining second-layer issue

For phase shifted source S_a T0, same nonsymmetric tensor p closure and mean0 (charge a outside H). Strong w shift proof from `ACTUAL_SAFE_THIN_SHELL_3PT_LOCALITY_ZH.md` uses only first derivative norm, not symmetry, so applies to t as vector. In addition nonsymmetric input index commutation follows exactly: D2 T=Src=DV_r−ũ P M_{Y t}P, hence

    D2(T S−S T)=[Src,S]−T[H,S]−[H,S]T.

At x0, Src local multiplication K'ψ, ψ K' and ψ t. Their commutators with fixed low S consist of sharp boundary multipliers plus O(R^-1) kinetic: normalized HS² O(b/V) from L2 spatial moments, b=O(R²). [H,S] same boundary form and kinetic; Schatten q boundary estimate and T S_p bound give normalized HS² O((b/V)^(1−2/p)) for products, 1/2=1/q+1/p. D2 coercivity yields ||TS−ST||_{normalized S2}=o(1), interpolate to S4 for p>4. Thus first-layer t and T input/output shifts are controlled, no artificial symmetry.

For ξ,τ sources in §3, local products and divergence tensor products have asymptotic phase locality under available first-layer shifts (p>6 if needed to interpolate L6 data strongly). But comparing **solutions** requires additionally [D,S] acting on ξ,τ themselves; current proof only D-energy/normalized S2 of their derivatives, not higher Schatten/spatial moments or weighted boundary trace. Root earlier generic energy obstruction shows this cannot be silently dropped. To complete curvature locality, need either second-layer bootstrap for divergence-source resolvents (differentiating introduces actual next tensor), or a signed dual estimate of only the seven integrands' new ξ/τ contributions. This is specific remaining issue, no direct χ derivative or fictitious nonlocality assumption.

No sampling; actual safe thin shell only; no original fixed-drive or critical Jp conclusion, Gate D unchanged.
