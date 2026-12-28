# 从 fixed five-frame reference rank 到真正 KL 弱系数下界（不把矩当 KL）

原 h=.004 five-frame, Gaussian positive-m passive reference, b,c distinct modes; fixed Gaussian detector (circular noise means ν_b=.00043839161449976796, ν_c=.0002236587457687685 as archived comparison). Weak J² chart with arbitrary bounded fixed coefficients λ=tJ, optional local cubic ε=sJ. Prior exact multi-lag rank gives lower norm of the coefficient of 4 measured signed power witnesses. This report converts to a genuine information lower bound in reference weak expansion, not actual fixed finite-drive KL or u=1.

For movie Y=(Y_0,...,Y_4), O_k=S_b(Y0)S_c(Y_k)−S_c(Y0)S_b(Y_k), k=1..4. Reversal of ENTIRE five-frame maps times0,k→4,4−k; by stationarity E_reverse O_k=−E_forward O_k even if witness is not pointwise odd on whole movie (could also symmetrize (O_k−O_k∘R)/2 and reduce variance). Independent detector noise across modes/times means its added conditional mean constants cancel in the antisym expectation, hence previous latent polynomial coefficient equals measured signed moment coefficient. Let P,Q forward/reverse laws, M=(P+Q)/2, d=(P−Q)/(P+Q). F vector measured E_P O. Then E_M[d O]=F and G=E_M[O O^T]. True Cauchy/Gram:
 E_M d² ≥ F^T G^+ F ≥ ||F||²/λ_max(G).
Actual orientation KL (reversal involution) I=2E_M[d atanh d] ≥2E_M d². No use of asymptotic normal distribution of observed statistic.

At J=0, distinct Fourier b,c Gaussian independent with circular power mean μ_i=1/q_i+ν_i, second moment E S_i²=2μ_i². By (a−b)²≤2a²+2b² independent across b,c modes even at distinct times, E O_k²≤16 μ_b² μ_c². Thus trace G_0≤64 μ_b² μ_c². At weak J and fixed chart t,s, finite-dimensional stationary response and detector moments continuous in reference stabilized analytic model; limsup trace G ≤trace G0. If F=J²(A+tB+sC)+o(J²) along fixed chart, strict residual r from ledger gives
 **liminf_{J→0} I/J⁴ ≥ r²/(32 μ_b² μ_c²)**.
Requirement of fixed bounded chart and analytic moment continuity is explicit; no uniform over unbounded t(J),s(J) or actual physical R→∞.

For m=2.974 original reference:
- R3 arbitrary λ only: lower >1.1702×10^-8;
- R4 arbitrary λ only: >1.3624×10^-8;
- R4 arbitrary λ+local cubic: >3.4645×10^-14.
Matched Gaussian m reference:
- R3 λ only >1.1719×10^-8;
- R4 λ only >1.3643×10^-8;
- R4 λ+cubic >3.4055×10^-14.
These strictly positive but small bounds are in nat per J⁴, using explicit original reference noise and exact rank ledger; not numerical IA of actual system. R3 rank3 not claimed.

Thus even allowing local gradient adjustments, this weak reference even camera cannot be exactly time-reversal blind. Actual interacting small-u continuity may transfer rank locally under same analytic source chart, not actual critical u=1. Gate D requires relative asymptotic *suppression* not exact zero at finite R; these are fixed positive reference floors, not a refutation of actual asymptotic differential scaling. No additional physics or gate changes.
