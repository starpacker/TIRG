# 原实际 R3 field-score 静态源：真实零模 covariance + 非可逆 Poisson 余项

Original H=0, active continuous M1 r=u=1,g=.02,123 real Fourier modes; same b,c powers and h=.004. Mathematical proof only using exact old true stationary density certificates, no physical sampling, no true trajectory/tangent integration, no confirmation or branch transfer. Complements previous field two-pole response. No signed nonzero or critical-scale claim.

## 1. Exact score decomposition

True field score s_H=∂H logρ satisfies L†s_H=∂_0 logρ. Actual stationary current v=b−∇logρ, so L†X0=−b_0+2∂_0logρ=∂_0logρ−v_0. Hence
    s_H=X0−Eρ X0+w,  L†w=v_0, E w=0.
Previous true finite-R field score domain applies. Actual original R3 Poincare gap≥1 (from synchronous contraction), energy identity ∫|∇w|²=−〈w,v_0〉 implies ||w||₂≤||v_0||₂. v_0 has true mean zero by stationary ∫ L X0=0 and score integration. For original exact Q=Q_bc fixed reference source, no H-dependent stationarity controls, ∂H M=Covρ(X0,Q)+〈w,Q〉=Covρ(X0,Q)+〈v_0,L^-1(Q−μQ)〉. This last expression uses actual centered Poisson inverse only, not reference. It exposes an independently defined static density covariance and true nonreversible correction, signed before absolute pricing. Ordinary static susceptibility alone cannot remove correction.

## 2. Exact signed static covariance price

Rebuild Q from original D, cube average (physical invariant symmetry, valid for same uniform H); no old root stationarity control. Original reference Y0=X0−.824, covariance equal to Cov(Y0,Q). Direct signed actual density pricing via recovered g4 residual radius .345526233362120686 and exact cube coefficients, Q, Y0, Y0 Q. All intervals outward:

 Q∈[−.000157673804,+.000160504629],
 E Y0∈[−.191420368033,+.209299189776],
 E[Y0 Q]∈[−.000135384199,+.000136399237].

Thus exact actual Cov(X0,Q)∈**[−.000168977687,+.000169400236]** (outer product interval for μY0 μQ). This is genuine original actual static signed covariance, not an inferred H-dependent stationary moment derivative; sign not resolved. No old optimized source controls or H finite difference assumed.

Zero shell v0=U0+T0: exact U0 polynomial from original Hodge coefficient h(a,k), even zero k has no use of nonzero-shell center.json residual. Actual U0 squared g4 price gives ||U0||₂≤.342332230090. Use inherited actual full nonlinear current decomposition `base/density_tri_sharp/PROOF.md`: D^−=D−2U+2P−2A*, ||P||₄≤.146926121506066584017, ||A*||₂≤.015918660718898639245, hence ||T0||₂≤.162844782225, and ||v0||₂≤.505177012315. No unsupported shell multiplicity improvement for zero mode. Then using previous actual ||Q||₂≤.009090409441, w term abs≤.004592265882. Exact original **∂H M∈[−.004761243569,+.004761666118]**. Improves former .009090409441 but still dominated by unknown Poisson correction.

## 3. Comparison OU inverse residual route: explicit negative result

Construct frozen Gaussian Lγ inverse ψ=P(Q) by nonzero Wick rank denominator −1/(Σ q_i) (no zero rank). Then Lψ=Q+D·∇ψ with full actual reference drift residual D, including exact zero constant e0. Since w is centered, exact
    〈w,Q〉=〈v0,ψ〉−〈w,D·∇ψ〉.
ψ computed explicitly; actual HC density transfer gives ||ψ||₂≤.000055379247, ||∇ψ||₄≤.002919414112. Price U0ψ via Cauchy ±.000018958102 (exact polynomial product started but stopped before expensive large expansion; no data rerun), T0ψ≤.000009018222. Thus main small, but global ||D||₄≤34.457959495249 by orbit representative exact Wick rank of D (including zero constant), vector Minkowski and HC. Actual residual ||D·∇ψ||₂≤.100597053211. w times residual fee ≤.050819318789 swamps main; resulting OU interval [−.051016272798,+.051016695347] worse than direct. Preserve negative route; a truly signed localized contraction or much better actual Poisson trial needed. No claim that comparison inverse actually solves interacting Poisson. Stopped expensive U0ψ product rather than launch large graph.

## 4. Updated strict ﬁxed-gap derivative envelope

Keep all previous two-pole source derivative fees (true score/projection/propagation) exactly unchanged. Substitute stricter direct |M_H|≤.004761666118 using exact bound above; static part ≤.000028967961, previous source .000033423260 and dynamic .000000045705. Therefore true original raw b,c response **|∂H F(.004)|≤.000062436925**, normalized by frozen original actual P_bP_c lower ≤.062729023750. Improvement over direct tangent ~202× and previous two-pole ~1.42×. This is still far above microscopic needed signed/relative field response and cannot prove sign/pJ nor critical family uniform estimates. Existing calibrated 512 contains no original H perturbation; no new integration requested. Gate D unchanged.

Reproduction `python fn_field_bc_field_static_score/static_score_price.py` exact rational arithmetic and directed square roots; source only old density algebra prefix and original previous proof JSON. Original source lineage transitive SHA in earlier reports. Output STATIC_SCORE_PRICE.json exact covariance and inverse pricing; all dependencies in SHA manifest.
