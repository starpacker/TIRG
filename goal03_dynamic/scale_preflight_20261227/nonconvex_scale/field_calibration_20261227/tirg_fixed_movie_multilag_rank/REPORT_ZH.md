# 原五帧电影内的多时距 rank 反证：pure J² 不可由单一 λ 或两个局域梯度同时普适消除

目标 original b,c power antisym in fixed five-frame camera, h=.004. 不再用 h→0 曲率和单一时距比较，而直接使用**原电影已经包含**的 4 个观测时距 h,2h,3h,4h。以下是严格 positive-m Gaussian OU weak second-order reference (R3/R4 original Fourier cutoff), no physical simulations or changed frame spacing. Actual interacting u=1 inference remains unproved.

## 1. Source and exact vector

Use original VJ=2P(φΔφ), Vλ=−P|∇φ|²−2P(φΔφ)=∇(.5∫φ²Kφ), optional local cubic gradient C2=−.5Pφ² (normal ordered, field constant separated). For original A-type even two distinct powers, construct weak quadratic coefficients over lags τ=k h:
 A_k=[J²]F(τ), B_k=[Jλ]F(τ), C_k=[Jε]F(τ) with ε C2. Both gradient-only paths reversible, including λ×ε, so vanish identically. For any scalars t,s, drift J VJ+tJ Vλ+sJ C2 yields vector weak coefficient A+tB+sC. This is a mathematical compensation test (stronger than allowed physical static calibration), not choosing actual parameter values or p_R. Independent uniform field and mass cross terms at Gaussian even camera obey known translation/parity zero, not assumed at u=1.

Exact OU support: nonzero hidden triads ±(b−c), ±(b+c) if retained, plus pure J zero-mediated channel. For each nonzero triad use independently verified full stationary+Dyson low kernel; for zero use explicit exact pair formula. Full gradient check exact intervals enclose 0. R3 misses b+c, R4 includes both. Independent original detector power noise doesn't affect cross distinct-mode covariance coefficients.

## 2. Strict rational rank results

Compute same analytic exponent integrals with τ=k h via I1(ka,kb)×k and I2(ka,kb,kc)×k² (h base fixed). Exact rational alternating Taylor exp enclosures, no floating precision claims. Source code verify.py imports previous audited kernel. LEDGER.json contains all exact coefficient intervals, six two-row minors, four three-row minors and quantitative lower bounds.

| positive mass reference | cutoff | det(A,B) of lags h,2h | min over t ||A+tB||₂ for 4 lags (lower) |
|---|---|---:|---:|
| 2.974 | R3 | [1.31647954,1.31647956]e−11 | >6.20351e−7 |
| 2.974 | R4 | [1.82274428,1.82274431]e−11 | >6.69354e−7 |
| matched 2.9078145815721927 | R3 | [1.33962961,1.33962964]e−11 | >6.23607e−7 |
| matched | R4 | [1.85249613,1.85249616]e−11 | >6.72848e−7 |

All strict rank2. Thus a single λ-like gradient cannot cancel pure J² simultaneously at h and 2h, even though one scalar lag can always choose compensating ratio (not physically authorized).

R4 **even if arbitrary additional local cubic compensation is allowed**:
| reference | det(A,B,C) across h,2h,3h | min_{t,s} ||A+tB+sC||₂ over 4 lags lower |
|---|---:|---:|
| m=2.974 | [2.97164292,2.97164295]e−21 | >1.06737e−9 |
| matched m | [3.06764814,3.06764818]e−21 | >1.06303e−9 |
This small but strictly nonzero rank3 certificate proves even two arbitrary local gradient adjustments cannot exactly remove all reference pure J² movie responses. R3 three-row determinant intervals include zero (no rank3 claim there); R4 gains the additional hidden low triad. Do not confuse nonzero determinant magnitude with KL or clinical/statistical acceptance. It is exact algebraic source separation.

For quantitative residual, exterior product identities:
 min||A+tB||²=||A∧B||²/||B||²,
 min||A+tB+sC||²=||A∧B∧C||²/||B∧C||² for rank2 compensation subspace.
Sum squared all minors, use outward rational lower abs numerators/upper denominators, square-root floor to 10^-18. No near-singular floating solve used. Report lower values deliberately rounded downward.

## 3. Actual physical significance and strict boundary

This is a cleaner fixed-movie noncollinearity certificate than comparing static curvature to one lag. Static source/eigenfield compensation cannot generically force complete A even arrow to vanish merely by one scalar choice; even adding local cubic gradient fails at R4 in this exact reference. For fixed finite R, if actual stabilized weak-parameter family is analytic in positive quartic u near0 (as earlier actual small-u proof), determinant continuity implies a nonzero interval of true interacting u>0 inherits this rank. It says nothing quantitative about actual u=1, large-R critical dynamic normalization, whether residual tends to zero with physical p/J, or full likelihood KL. It cannot be a Gate D PASS or justify choosing a different threshold. No new physical acquisitions; strengthens need for actual propagated low kernel rank/cancellation proof, not high cutoff suppression alone.
