# Actual moving-bridge hidden generator: exact strain derivative and bare M1 commutator obstruction

Audit of `tirg_actual_bridge_covariant_schur/REPORT_ZH.md`: PASS. Actual μ_t, material 𝒟_t=∂t+T_t, projection C_t=[𝒟_t,P_t], skew K_t=[P_t,C_t], compatible ∇_t=𝒟_t+K_t, [∇,P]=0. Forward ∇+(S−K), reverse ∇−(S+K) correct; K offdiag, QQ instantaneous symmetric in compatible frame. Adjacent swaps of finite bounded contraction exponentials give stated time-integrated commutator bound by double Duhamel, no extension to unbounded domains assumed.

## Exact strain derivative of the instantaneous symmetric generator

On open interframe intervals, J_t actual conditional current, S_t=Δ+∇log μ_t·∇. For suitably regular f,g, material derivative of gradient is 𝒟∇f=∇𝒟 f−(DJ_t)^T∇f (DJ convention output row/input column). Under posterior continuity ∂t μ=−div(μ J), differentiate the true form 〈f,Sg〉=−Eμ∇f·∇g. Subtract terms with 𝒟 f and 𝒟 g, obtaining

**〈f,[𝒟,S]g〉=Eμ [∇f·(DJ_t+DJ_t^T)∇g].**

Equivalently [𝒟,S]=−μ^{-1}div(μ(DJ+DJ^T)∇) on common smooth domain. In ∇-parallel frame the derivative of A_Q=Q S Q is
 Q[∇,S]Q = Q[𝒟,S]Q+Q[K,S]Q.
Projection offdiag identity gives Q[K,S]Q=−C_QP S_PQ−S_QP C_PQ (C selfadjoint, K_QP=−C_QP). Thus actual ordering variation depends on true bridge strain and joint conditional mixed feedback. The first term requires actual J_t=εv+∇log F_+−∇log F_- and second actual conditional offdiag C, not bare passive gap. This calculation is form identity; no global time-dependent operator bound proved.

## Bare actual quadratic M1 strain has a transfer-charge simplification, not commutativity

Use normalized real Fourier basis e_i, K=−9Δ, β=9P|∇φ|². For actual bare +gβ, Dβ y=18P(∇φ·∇y). Periodic spatial IBP gives
 〈e_i,sym(Dβ)e_j〉=9∫∇φ·∇(e_i e_j)=∫(Kφ)e_i e_j.
Thus sym Dβ=P M_{Kφ}P, coefficient Σ_l K_l X_l c_{ijl}, c_{ijl}=∫e_i e_j e_l. Only transfer momentum carries K_l, not individual high receiver derivatives. Useful for fixed small transfer block but no uniform full-field estimate. Score/current and posterior message strains are additional exact quantities.

Indeed the separate active-strain contribution to [𝒟,S] has principal second derivative coefficient −2g Σ_l K_l X_l c_{ijl}. Its commutator with the Laplacian in S has third derivative principal symbol
 −4g Σ_{i,j,l} K_l c_{ijl} ξ_i ξ_j ξ_l = −(4g/3)Σ (K_i+K_j+K_l)c_{ijl} ξ_i ξ_j ξ_l.
For the neutral triad b,c,−(b+c), all distinct and retained R≥4, the real cosine triple coupling is nonzero and K sum=180. Thus this separate physical active part is not generically zero even for fixed low triad, and quadratic dispersion alone cannot prove commutativity of transported hidden symmetric operators. Other score/message Hessians and compression K/S feedback may cancel it; no assertion actual complete commutator nonzero or sign. No extrapolation of principal symbol to a norm bound for unbounded A_t or to a specific observed power score, no physical acquisition. Current Jp/Gate D unresolved.
